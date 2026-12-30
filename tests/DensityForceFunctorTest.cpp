#include <gtest/gtest.h>

#include <array>

#include "DensityForceFunctor.h"
#include "SPHParticle.h"

namespace {

SPHParticle makeParticle(const std::array<double, 3> &pos, const std::array<double, 3> &vel, unsigned long id,
                         double mass, double h, double cs, double density, double pressure) {
  SPHParticle p(pos, vel, id, mass, h, cs);
  p.setDensity(density);
  p.setPressure(pressure);
  return p;
}

TEST(DensityForceFunctorTest, MetadataFlagsMatchExpectations) {
  DensityForceFunctor<SPHParticle> functor(0.25, 1.0, 1.0);

  EXPECT_EQ(functor.getName(), "SPHDensityForceFunctor");
  EXPECT_TRUE(functor.isRelevantForTuning());
  EXPECT_TRUE(functor.allowsNewton3());
  EXPECT_TRUE(functor.allowsNonNewton3());
}

TEST(DensityForceFunctorTest, SkipsDummyParticles) {
  DensityForceFunctor<SPHParticle> functor(0.25, 1.0, 1.0);

  auto i = makeParticle({0.1, 0.0, 0.0}, {-1.0, 0.0, 0.0}, 0, 1.0, 0.1, 20.0, 1000.0, 500.0);
  auto j = makeParticle({0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, 1, 1.0, 0.1, 20.0, 1000.0, 500.0);
  j.setOwnershipState(autopas::OwnershipState::dummy);

  functor.AoSFunctor(i, j, true);

  EXPECT_DOUBLE_EQ(i.getDensityDot(), 0.0);
  EXPECT_DOUBLE_EQ(i.getEngDot(), 0.0);
  EXPECT_EQ(i.getAcceleration(), (std::array<double, 3>{0.0, 0.0, 0.0}));
  EXPECT_EQ(j.getAcceleration(), (std::array<double, 3>{0.0, 0.0, 0.0}));
}

TEST(DensityForceFunctorTest, SkipsPairsAtOrBeyondCutoff) {
  const double h = 0.1;
  const double cutoff = 2.5 * h;
  DensityForceFunctor<SPHParticle> functor(cutoff, 1.0, 1.0);

  auto i = makeParticle({cutoff, 0.0, 0.0}, {-1.0, 0.0, 0.0}, 0, 1.0, h, 20.0, 1000.0, 500.0);
  auto j = makeParticle({0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, 1, 1.0, h, 20.0, 1000.0, 500.0);

  functor.AoSFunctor(i, j, true);

  EXPECT_DOUBLE_EQ(i.getDensityDot(), 0.0);
  EXPECT_EQ(i.getAcceleration(), (std::array<double, 3>{0.0, 0.0, 0.0}));
  EXPECT_EQ(j.getAcceleration(), (std::array<double, 3>{0.0, 0.0, 0.0}));
}

TEST(DensityForceFunctorTest, PressureRepelsStationaryParticlesAndConservesMomentum) {
  const double h = 0.1;
  const double cutoff = 2.5 * h;
  DensityForceFunctor<SPHParticle> functor(cutoff, 1.0, 1.0);

  auto i = makeParticle({0.1, 0.0, 0.0}, {0.0, 0.0, 0.0}, 0, 2.0, h, 20.0, 1000.0, 1200.0);
  auto j = makeParticle({0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, 1, 3.0, h, 20.0, 1000.0, 800.0);

  functor.AoSFunctor(i, j, true);

  // Zero relative velocity -> zero density and energy derivatives
  EXPECT_DOUBLE_EQ(i.getDensityDot(), 0.0);
  EXPECT_DOUBLE_EQ(j.getDensityDot(), 0.0);
  EXPECT_DOUBLE_EQ(i.getEngDot(), 0.0);
  EXPECT_DOUBLE_EQ(j.getEngDot(), 0.0);

  // Repulsive along x-axis (i pushed +x, j pushed -x)
  EXPECT_GT(i.getAcceleration()[0], 0.0);
  EXPECT_LT(j.getAcceleration()[0], 0.0);
  EXPECT_DOUBLE_EQ(i.getAcceleration()[1], 0.0);
  EXPECT_DOUBLE_EQ(i.getAcceleration()[2], 0.0);
  EXPECT_DOUBLE_EQ(j.getAcceleration()[1], 0.0);
  EXPECT_DOUBLE_EQ(j.getAcceleration()[2], 0.0);

  // Linear momentum conservation: m_i * a_i + m_j * a_j = 0
  for (size_t d = 0; d < 3; ++d) {
    EXPECT_NEAR(i.getMass() * i.getAcceleration()[d] + j.getMass() * j.getAcceleration()[d], 0.0, 1e-12);
  }
}

TEST(DensityForceFunctorTest, ArtificialViscosityActsOnlyWhenApproaching) {
  const double h = 0.1;
  const double cutoff = 2.5 * h;
  DensityForceFunctor<SPHParticle> functor(cutoff, 1.0, 1.0);

  // Zero pressure so only artificial viscosity can produce acceleration
  auto iApproach = makeParticle({0.1, 0.0, 0.0}, {-1.0, 0.0, 0.0}, 0, 1.0, h, 20.0, 1000.0, 0.0);
  auto jApproach = makeParticle({0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, 1, 1.0, h, 20.0, 1000.0, 0.0);
  functor.AoSFunctor(iApproach, jApproach, true);

  EXPECT_GT(iApproach.getAcceleration()[0], 0.0);
  EXPECT_LT(jApproach.getAcceleration()[0], 0.0);
  EXPECT_GT(iApproach.getDensityDot(), 0.0);

  auto iRecede = makeParticle({0.1, 0.0, 0.0}, {1.0, 0.0, 0.0}, 0, 1.0, h, 20.0, 1000.0, 0.0);
  auto jRecede = makeParticle({0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, 1, 1.0, h, 20.0, 1000.0, 0.0);
  functor.AoSFunctor(iRecede, jRecede, true);

  EXPECT_EQ(iRecede.getAcceleration(), (std::array<double, 3>{0.0, 0.0, 0.0}));
  EXPECT_EQ(jRecede.getAcceleration(), (std::array<double, 3>{0.0, 0.0, 0.0}));
  EXPECT_LT(iRecede.getDensityDot(), 0.0);
}

TEST(DensityForceFunctorTest, Newton3MatchesSymmetricNonNewton3ForDensityAndForce) {
  const double h = 0.1;
  const double cutoff = 2.5 * h;
  DensityForceFunctor<SPHParticle> functor(cutoff, 1.0, 1.0);

  auto iN3 = makeParticle({0.08, 0.04, -0.02}, {-0.5, 0.2, 0.1}, 0, 1.5, h, 20.0, 1010.0, 4000.0);
  auto jN3 = makeParticle({0.0, 0.0, 0.0}, {0.1, -0.3, 0.05}, 1, 2.0, h, 20.0, 1005.0, 2000.0);

  auto iNoN3 = iN3;
  auto jNoN3 = jN3;

  functor.AoSFunctor(iN3, jN3, true);
  functor.AoSFunctor(iNoN3, jNoN3, false);
  functor.AoSFunctor(jNoN3, iNoN3, false);

  EXPECT_NEAR(iN3.getDensityDot(), iNoN3.getDensityDot(), 1e-12);
  EXPECT_NEAR(jN3.getDensityDot(), jNoN3.getDensityDot(), 1e-12);
  EXPECT_NEAR(iN3.getEngDot(), iNoN3.getEngDot(), 1e-12);

  for (size_t d = 0; d < 3; ++d) {
    EXPECT_NEAR(iN3.getAcceleration()[d], iNoN3.getAcceleration()[d], 1e-12);
    EXPECT_NEAR(jN3.getAcceleration()[d], jNoN3.getAcceleration()[d], 1e-12);
  }
}

}  // namespace
