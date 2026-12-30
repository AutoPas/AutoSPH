#include <gtest/gtest.h>

#include <array>

#include "SPHParticle.h"

namespace {

TEST(SPHParticleTest, DefaultConstructorInitializesZeroState) {
  SPHParticle p;

  EXPECT_DOUBLE_EQ(p.getMass(), 0.0);
  EXPECT_DOUBLE_EQ(p.getSmoothingLength(), 0.0);
  EXPECT_DOUBLE_EQ(p.getDensity(), 0.0);
  EXPECT_DOUBLE_EQ(p.getDensityDot(), 0.0);
  EXPECT_DOUBLE_EQ(p.getSoundSpeed(), 0.0);
  EXPECT_DOUBLE_EQ(p.getPressure(), 0.0);
  EXPECT_DOUBLE_EQ(p.getEngDot(), 0.0);
  EXPECT_EQ(p.getAcceleration(), (std::array<double, 3>{0.0, 0.0, 0.0}));
  EXPECT_EQ(p.getVel_half(), (std::array<double, 3>{0.0, 0.0, 0.0}));
  EXPECT_FALSE(p.isBoundary());
  EXPECT_FALSE(p.isGhost());
}

TEST(SPHParticleTest, ParameterizedConstructorSetsCoreProperties) {
  const std::array<double, 3> pos{1.0, 2.0, 3.0};
  const std::array<double, 3> vel{-0.5, 0.25, 1.5};
  SPHParticle p(pos, vel, 42ul, 0.75, 0.012, 20.0);

  EXPECT_EQ(p.getR(), pos);
  EXPECT_EQ(p.getV(), vel);
  EXPECT_EQ(p.getID(), 42ul);
  EXPECT_DOUBLE_EQ(p.getMass(), 0.75);
  EXPECT_DOUBLE_EQ(p.getSmoothingLength(), 0.012);
  EXPECT_DOUBLE_EQ(p.getSoundSpeed(), 20.0);
  EXPECT_DOUBLE_EQ(p.getDensity(), 0.0);
  EXPECT_DOUBLE_EQ(p.getPressure(), 0.0);
}

TEST(SPHParticleTest, SettersAccumulatorsAndFlagsWork) {
  SPHParticle p({0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, 1ul, 1.0, 0.1, 10.0);

  p.setDensity(1000.0);
  p.addDensity(25.5);
  EXPECT_DOUBLE_EQ(p.getDensity(), 1025.5);

  p.setDensityDot(1.5);
  p.addDensityDot(-0.5);
  EXPECT_DOUBLE_EQ(p.getDensityDot(), 1.0);

  p.setAcceleration({1.0, -2.0, 3.0});
  p.addAcceleration({0.5, 2.0, -1.0});
  p.subAcceleration({0.25, 1.0, 0.5});
  EXPECT_DOUBLE_EQ(p.getAcceleration()[0], 1.25);
  EXPECT_DOUBLE_EQ(p.getAcceleration()[1], -1.0);
  EXPECT_DOUBLE_EQ(p.getAcceleration()[2], 1.5);

  p.setEngDot(2.0);
  p.addEngDot(3.5);
  EXPECT_DOUBLE_EQ(p.getEngDot(), 5.5);

  p.setPressure(123.4);
  EXPECT_DOUBLE_EQ(p.getPressure(), 123.4);

  p.setVel_half({0.1, 0.2, 0.3});
  EXPECT_EQ(p.getVel_half(), (std::array<double, 3>{0.1, 0.2, 0.3}));

  p.setIsBoundary(true);
  EXPECT_TRUE(p.isBoundary());
  p.setIsGhost(true);
  EXPECT_TRUE(p.isGhost());
}

TEST(SPHParticleTest, CalcPressureFollowsClampedLinearEOS) {
  SPHParticle p({0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, 1ul, 1.0, 0.1, 20.0);
  const double rho0 = 1000.0;

  // Compression: p = c_s^2 * (rho - rho0)
  p.setDensity(1005.0);
  p.calcPressure(rho0);
  EXPECT_DOUBLE_EQ(p.getPressure(), 20.0 * 20.0 * 5.0);

  // At reference density: p = 0
  p.setDensity(1000.0);
  p.calcPressure(rho0);
  EXPECT_DOUBLE_EQ(p.getPressure(), 0.0);

  // Below reference density (positive): clamped to 0
  p.setDensity(950.0);
  p.calcPressure(rho0);
  EXPECT_DOUBLE_EQ(p.getPressure(), 0.0);

  // Non-positive density: early return, leaves existing pressure unchanged
  p.setPressure(99.0);
  p.setDensity(0.0);
  p.calcPressure(rho0);
  EXPECT_DOUBLE_EQ(p.getPressure(), 99.0);

  p.setDensity(-10.0);
  p.calcPressure(rho0);
  EXPECT_DOUBLE_EQ(p.getPressure(), 99.0);
}

TEST(SPHParticleTest, SoAAttributeGettersAndSettersRoundTrip) {
  SPHParticle p({1.0, 2.0, 3.0}, {4.0, 5.0, 6.0}, 7ul, 1.25, 0.05, 15.0);

  EXPECT_EQ(p.get<SPHParticle::AttributeNames::ptr>(), &p);
  EXPECT_DOUBLE_EQ(p.get<SPHParticle::AttributeNames::mass>(), 1.25);
  EXPECT_DOUBLE_EQ(p.get<SPHParticle::AttributeNames::smth>(), 0.05);
  EXPECT_DOUBLE_EQ(p.get<SPHParticle::AttributeNames::soundSpeed>(), 15.0);

  p.set<SPHParticle::AttributeNames::posX>(10.0);
  p.set<SPHParticle::AttributeNames::posY>(20.0);
  p.set<SPHParticle::AttributeNames::posZ>(30.0);
  EXPECT_EQ(p.getR(), (std::array<double, 3>{10.0, 20.0, 30.0}));
  EXPECT_DOUBLE_EQ(p.get<SPHParticle::AttributeNames::posX>(), 10.0);
  EXPECT_DOUBLE_EQ(p.get<SPHParticle::AttributeNames::posY>(), 20.0);
  EXPECT_DOUBLE_EQ(p.get<SPHParticle::AttributeNames::posZ>(), 30.0);

  p.set<SPHParticle::AttributeNames::velX>(-1.0);
  p.set<SPHParticle::AttributeNames::velY>(-2.0);
  p.set<SPHParticle::AttributeNames::velZ>(-3.0);
  EXPECT_EQ(p.getV(), (std::array<double, 3>{-1.0, -2.0, -3.0}));

  p.set<SPHParticle::AttributeNames::density>(1010.0);
  p.set<SPHParticle::AttributeNames::densityDot>(0.5);
  p.set<SPHParticle::AttributeNames::pressure>(4000.0);
  p.set<SPHParticle::AttributeNames::accX>(0.1);
  p.set<SPHParticle::AttributeNames::accY>(0.2);
  p.set<SPHParticle::AttributeNames::accZ>(0.3);
  p.set<SPHParticle::AttributeNames::engDot>(0.75);
  p.set<SPHParticle::AttributeNames::ownershipState>(autopas::OwnershipState::halo);

  EXPECT_DOUBLE_EQ(p.get<SPHParticle::AttributeNames::density>(), 1010.0);
  EXPECT_DOUBLE_EQ(p.get<SPHParticle::AttributeNames::densityDot>(), 0.5);
  EXPECT_DOUBLE_EQ(p.get<SPHParticle::AttributeNames::pressure>(), 4000.0);
  EXPECT_DOUBLE_EQ(p.get<SPHParticle::AttributeNames::accX>(), 0.1);
  EXPECT_DOUBLE_EQ(p.get<SPHParticle::AttributeNames::accY>(), 0.2);
  EXPECT_DOUBLE_EQ(p.get<SPHParticle::AttributeNames::accZ>(), 0.3);
  EXPECT_DOUBLE_EQ(p.get<SPHParticle::AttributeNames::engDot>(), 0.75);
  EXPECT_EQ(p.get<SPHParticle::AttributeNames::ownershipState>(), autopas::OwnershipState::halo);
}

}  // namespace
