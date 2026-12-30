#include <gtest/gtest.h>

#include <array>
#include <vector>

#include "SimulationHelpers.h"

namespace {

void initContainer(AutoPasContainer &container, const std::array<double, 3> &boxMin = {0.0, 0.0, 0.0},
                   const std::array<double, 3> &boxMax = {1.0, 1.0, 1.0}, double cutoff = 0.2) {
  container.setBoxMin(boxMin);
  container.setBoxMax(boxMax);
  container.setCutoff(cutoff);
  container.setVerletSkin(0.05);
  container.setVerletRebuildFrequency(2);
  container.setAllowedContainers({autopas::ContainerOption::directSum});
  container.setAllowedTraversals({autopas::TraversalOption::ds_sequential});
  container.setAllowedDataLayouts({autopas::DataLayoutOption::aos});
  container.init();
}

TEST(SimulationHelpersTest, InitializeAndUpdatePressureApplyEOS) {
  AutoPasContainer container;
  initContainer(container);

  SPHParticle p1({0.2, 0.2, 0.2}, {0.0, 0.0, 0.0}, 0, 1.0, 0.05, 10.0);
  p1.setDensity(1010.0);
  SPHParticle p2({0.8, 0.8, 0.8}, {0.0, 0.0, 0.0}, 1, 1.0, 0.05, 10.0);
  p2.setDensity(990.0);

  container.addParticle(p1);
  container.addParticle(p2);

  InitializePressure(container, 1000.0);

  for (auto p = container.begin(autopas::IteratorBehavior::owned); p.isValid(); ++p) {
    if (p->getID() == 0) {
      EXPECT_DOUBLE_EQ(p->getPressure(), 1000.0);
    } else {
      EXPECT_DOUBLE_EQ(p->getPressure(), 0.0);
    }
    p->setDensity(1020.0);
  }

  updatePressure(container, 1000.0);
  for (auto p = container.begin(autopas::IteratorBehavior::owned); p.isValid(); ++p) {
    EXPECT_DOUBLE_EQ(p->getPressure(), 2000.0);
  }
}

TEST(SimulationHelpersTest, AddExternalForceAccumulatesAcceleration) {
  AutoPasContainer container;
  initContainer(container);
  SPHParticle p({0.5, 0.5, 0.5}, {0.0, 0.0, 0.0}, 0, 1.0, 0.05, 10.0);
  p.setAcceleration({1.0, 2.0, 3.0});
  container.addParticle(p);

  addExternalForce(container, {0.0, -9.81, 0.5});

  auto it = container.begin(autopas::IteratorBehavior::owned);
  ASSERT_TRUE(it.isValid());
  EXPECT_DOUBLE_EQ(it->getAcceleration()[0], 1.0);
  EXPECT_DOUBLE_EQ(it->getAcceleration()[1], -7.81);
  EXPECT_DOUBLE_EQ(it->getAcceleration()[2], 3.5);
}

TEST(SimulationHelpersTest, EulerStepUpdatesVelocityPositionAndDensity) {
  AutoPasContainer container;
  initContainer(container);
  SPHParticle p({0.5, 0.5, 0.5}, {1.0, 0.0, -0.5}, 0, 1.0, 0.05, 10.0);
  p.setAcceleration({0.0, -10.0, 2.0});
  p.setDensity(1000.0);
  p.setDensityDot(50.0);
  container.addParticle(p);

  const double dt = 0.01;
  eulerStep(container, dt);

  auto it = container.begin(autopas::IteratorBehavior::owned);
  ASSERT_TRUE(it.isValid());
  EXPECT_NEAR(it->getV()[0], 1.0, 1e-12);
  EXPECT_NEAR(it->getV()[1], -0.1, 1e-12);
  EXPECT_NEAR(it->getV()[2], -0.48, 1e-12);
  EXPECT_NEAR(it->getR()[0], 0.5 + 1.0 * dt, 1e-12);
  EXPECT_NEAR(it->getR()[1], 0.5 - 0.1 * dt, 1e-12);
  EXPECT_NEAR(it->getR()[2], 0.5 - 0.48 * dt, 1e-12);
  EXPECT_NEAR(it->getDensity(), 1000.5, 1e-12);
}

TEST(SimulationHelpersTest, VelocityVerletIsExactForConstantAcceleration) {
  AutoPasContainer container;
  initContainer(container, {0.0, 0.0, 0.0}, {10.0, 10.0, 10.0}, 0.2);

  const std::array<double, 3> r0{1.0, 5.0, 2.0};
  const std::array<double, 3> v0{0.5, 1.0, -0.25};
  const std::array<double, 3> acc{0.2, -9.8, 0.1};

  SPHParticle p(r0, v0, 0, 1.0, 0.05, 10.0);
  p.setAcceleration(acc);
  p.setDensity(1000.0);
  container.addParticle(p);

  const double dt = 0.01;
  const int steps = 50;
  for (int s = 0; s < steps; ++s) {
    velocityVerletFirstStep(container, dt);
    velocityVerletSecondStep(container, dt);
  }

  const double t = dt * steps;
  auto it = container.begin(autopas::IteratorBehavior::owned);
  ASSERT_TRUE(it.isValid());
  for (size_t d = 0; d < 3; ++d) {
    const double expectedR = r0[d] + v0[d] * t + 0.5 * acc[d] * t * t;
    const double expectedV = v0[d] + acc[d] * t;
    EXPECT_NEAR(it->getR()[d], expectedR, 1e-11);
    EXPECT_NEAR(it->getV()[d], expectedV, 1e-11);
  }
}

TEST(SimulationHelpersTest, AddEnteringParticlesReflectsAcrossWalls) {
  AutoPasContainer container;
  initContainer(container, {0.0, 0.0, 0.0}, {1.0, 1.0, 1.0}, 0.2);

  SPHParticle pMin({-0.05, 0.5, 0.5}, {-2.0, 1.0, 0.5}, 0, 1.0, 0.05, 10.0);
  SPHParticle pMax({0.5, 1.08, 1.02}, {0.3, 4.0, 1.5}, 1, 1.0, 0.05, 10.0);
  std::vector<SPHParticle> invalid{pMin, pMax};

  addEnteringParticles(container, invalid);
  EXPECT_EQ(container.getNumberOfParticles(autopas::IteratorBehavior::owned), 2u);

  for (auto p = container.begin(autopas::IteratorBehavior::owned); p.isValid(); ++p) {
    if (p->getID() == 0) {
      EXPECT_NEAR(p->getR()[0], 0.05, 1e-12);
      EXPECT_NEAR(p->getR()[1], 0.5, 1e-12);
      EXPECT_NEAR(p->getR()[2], 0.5, 1e-12);
      EXPECT_DOUBLE_EQ(p->getV()[0], 2.0);
      EXPECT_DOUBLE_EQ(p->getV()[1], 1.0);
      EXPECT_DOUBLE_EQ(p->getV()[2], 0.5);
    } else {
      EXPECT_NEAR(p->getR()[0], 0.5, 1e-12);
      EXPECT_NEAR(p->getR()[1], 0.92, 1e-12);
      EXPECT_NEAR(p->getR()[2], 0.98, 1e-12);
      EXPECT_DOUBLE_EQ(p->getV()[0], 0.3);
      EXPECT_DOUBLE_EQ(p->getV()[1], -4.0);
      EXPECT_DOUBLE_EQ(p->getV()[2], -1.5);
    }
  }
}

TEST(SimulationHelpersTest, CalculateGhostPosVelMirrorsOnlyNearWalls) {
  double pos = 0.5;
  double vel = 1.5;
  EXPECT_FALSE(calculateGhostPosVel(pos, vel, 0.0, 1.0, 0.2, 0.01));
  EXPECT_DOUBLE_EQ(pos, 0.5);
  EXPECT_DOUBLE_EQ(vel, 1.5);

  pos = 0.05;
  vel = -2.0;
  EXPECT_TRUE(calculateGhostPosVel(pos, vel, 0.0, 1.0, 0.2, 0.01));
  EXPECT_NEAR(pos, -0.06, 1e-12);
  EXPECT_DOUBLE_EQ(vel, 2.0);

  pos = 0.95;
  vel = 3.0;
  EXPECT_TRUE(calculateGhostPosVel(pos, vel, 0.0, 1.0, 0.2, 0.01));
  EXPECT_NEAR(pos, 1.06, 1e-12);
  EXPECT_DOUBLE_EQ(vel, -3.0);
}

TEST(SimulationHelpersTest, GenerateGhostParticlesProducesExpectedCountsAndProperties) {
  const double cutoff = 0.2;
  const double spacing = 0.01;
  const double pressureFactor = 2.5;

  // Interior particle: 0 ghosts
  {
    AutoPasContainer container;
    initContainer(container, {0.0, 0.0, 0.0}, {1.0, 1.0, 1.0}, cutoff);
    SPHParticle p({0.5, 0.5, 0.5}, {1.0, 2.0, 3.0}, 0, 1.0, 0.08, 20.0);
    p.setPressure(100.0);
    container.addParticle(p);

    generateGhostParticles(container, cutoff, spacing, pressureFactor);
    EXPECT_EQ(container.getNumberOfParticles(autopas::IteratorBehavior::halo), 0u);
  }

  // Near 1 wall: 1 ghost
  {
    AutoPasContainer container;
    initContainer(container, {0.0, 0.0, 0.0}, {1.0, 1.0, 1.0}, cutoff);
    SPHParticle p({0.05, 0.5, 0.5}, {1.0, 2.0, 3.0}, 0, 1.0, 0.08, 20.0);
    p.setPressure(100.0);
    container.addParticle(p);

    generateGhostParticles(container, cutoff, spacing, pressureFactor);
    ASSERT_EQ(container.getNumberOfParticles(autopas::IteratorBehavior::halo), 1u);

    auto g = container.begin(autopas::IteratorBehavior::halo);
    ASSERT_TRUE(g.isValid());
    EXPECT_TRUE(g->isGhost());
    EXPECT_NEAR(g->getR()[0], -0.06, 1e-12);
    EXPECT_NEAR(g->getR()[1], 0.5, 1e-12);
    EXPECT_NEAR(g->getR()[2], 0.5, 1e-12);
    EXPECT_DOUBLE_EQ(g->getV()[0], -1.0);
    EXPECT_DOUBLE_EQ(g->getV()[1], 2.0);
    EXPECT_DOUBLE_EQ(g->getV()[2], 3.0);
    EXPECT_DOUBLE_EQ(g->getPressure(), 250.0);
  }

  // Near 1 edge (2 walls): 3 ghosts
  {
    AutoPasContainer container;
    initContainer(container, {0.0, 0.0, 0.0}, {1.0, 1.0, 1.0}, cutoff);
    SPHParticle p({0.05, 0.05, 0.5}, {1.0, 2.0, 3.0}, 0, 1.0, 0.08, 20.0);
    container.addParticle(p);

    generateGhostParticles(container, cutoff, spacing, pressureFactor);
    EXPECT_EQ(container.getNumberOfParticles(autopas::IteratorBehavior::halo), 3u);
  }

  // Near 1 corner (3 walls): 7 ghosts
  {
    AutoPasContainer container;
    initContainer(container, {0.0, 0.0, 0.0}, {1.0, 1.0, 1.0}, cutoff);
    SPHParticle p({0.05, 0.05, 0.05}, {1.0, 2.0, 3.0}, 0, 1.0, 0.08, 20.0);
    container.addParticle(p);

    generateGhostParticles(container, cutoff, spacing, pressureFactor);
    EXPECT_EQ(container.getNumberOfParticles(autopas::IteratorBehavior::halo), 7u);
  }
}

TEST(SimulationHelpersTest, CalculateDensityForceResetsStaleValuesAndComputesInteractions) {
  const double h = 0.08;
  const double cutoff = 2.5 * h;
  AutoPasContainer container;
  initContainer(container, {0.0, 0.0, 0.0}, {1.0, 1.0, 1.0}, cutoff);

  SPHParticle p1({0.45, 0.5, 0.5}, {0.0, 0.0, 0.0}, 0, 1.0, h, 20.0);
  p1.setDensity(1000.0);
  p1.setPressure(500.0);
  p1.setAcceleration({99.0, 99.0, 99.0});
  p1.setDensityDot(42.0);
  p1.setEngDot(42.0);

  SPHParticle p2({0.55, 0.5, 0.5}, {0.0, 0.0, 0.0}, 1, 1.0, h, 20.0);
  p2.setDensity(1000.0);
  p2.setPressure(500.0);

  container.addParticle(p1);
  container.addParticle(p2);

  DensityForceFunctor<SPHParticle> functor(cutoff, 1.0, 1.0);
  calculateDensityForce(container, functor);

  for (auto p = container.begin(autopas::IteratorBehavior::owned); p.isValid(); ++p) {
    EXPECT_DOUBLE_EQ(p->getDensityDot(), 0.0);
    EXPECT_DOUBLE_EQ(p->getEngDot(), 0.0);
    EXPECT_DOUBLE_EQ(p->getAcceleration()[1], 0.0);
    EXPECT_DOUBLE_EQ(p->getAcceleration()[2], 0.0);
    if (p->getID() == 0) {
      EXPECT_LT(p->getAcceleration()[0], 0.0);
    } else {
      EXPECT_GT(p->getAcceleration()[0], 0.0);
    }
  }
}

}  // namespace
