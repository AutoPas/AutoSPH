/**
 * @file SimulationHelpers.h
 * Time-integration, pressure update, external force, boundary reflection, and ghost-particle helpers for AutoSPH.
 */

#pragma once

#include <array>
#include <cmath>
#include <vector>

#include "DensityForceFunctor.h"
#include "SPHParticle.h"
#include "autopas/AutoPas.h"
#include "autopas/utils/ArrayMath.h"

/**
 * Simple alias for the AutoPas container parameterized on SPHParticle.
 */
using AutoPasContainer = autopas::AutoPas<SPHParticle>;

/**
 * Initializes pressure for all owned particles from the reference density.
 * @param sphSystem AutoPas container holding the simulation particles.
 * @param density_0 Reference rest density.
 */
inline void InitializePressure(AutoPasContainer &sphSystem, double density_0) {
  AutoPasLog(INFO, "Pressure initialization started");
  for (auto part = sphSystem.begin(autopas::IteratorBehavior::owned); part.isValid(); ++part) {
    part->calcPressure(density_0);
  }
  AutoPasLog(INFO, "Pressure initialization completed");
}

/**
 * Advances particle velocity, position, density, and energy by one explicit Euler step.
 * @param sphSystem AutoPas container holding the simulation particles.
 * @param dt Time step size.
 */
inline void eulerStep(AutoPasContainer &sphSystem, const double dt) {
  using namespace autopas::utils::ArrayMath::literals;

  AUTOPAS_OPENMP(parallel)
  for (auto part = sphSystem.begin(autopas::IteratorBehavior::owned); part.isValid(); ++part) {
    part->addV(part->getAcceleration() * dt);
    part->addR(part->getV() * dt);
    part->addDensity(part->getDensityDot() * dt);
    part->addEnergy(part->getEngDot() * dt);
  }
}

/**
 * Performs the first half of a Velocity Verlet step (half velocity kick, full position/density/energy drift).
 * @param sphSystem AutoPas container holding the simulation particles.
 * @param dt Time step size.
 */
inline void velocityVerletFirstStep(AutoPasContainer &sphSystem, const double dt) {
  using namespace autopas::utils::ArrayMath::literals;

  AUTOPAS_OPENMP(parallel)
  for (auto part = sphSystem.begin(autopas::IteratorBehavior::owned); part.isValid(); ++part) {
    part->addV(part->getAcceleration() * dt * 0.5);
    part->addR(part->getV() * dt);
    part->addDensity(part->getDensityDot() * dt);
    part->addEnergy(part->getEngDot() * dt);
  }
}

/**
 * Performs the second half of a Velocity Verlet step (completing the velocity kick using updated accelerations).
 * @param sphSystem AutoPas container holding the simulation particles.
 * @param dt Time step size.
 */
inline void velocityVerletSecondStep(AutoPasContainer &sphSystem, const double dt) {
  using namespace autopas::utils::ArrayMath::literals;

  AUTOPAS_OPENMP(parallel)
  for (auto part = sphSystem.begin(autopas::IteratorBehavior::owned); part.isValid(); ++part) {
    part->addV(part->getAcceleration() * dt * 0.5);
  }
}

/**
 * Recomputes pressure for all owned particles in parallel using the equation of state.
 * @param sphSystem AutoPas container holding the simulation particles.
 * @param density_0 Reference rest density.
 */
inline void updatePressure(AutoPasContainer &sphSystem, double density_0) {
  AUTOPAS_OPENMP(parallel)
  for (auto part = sphSystem.begin(autopas::IteratorBehavior::owned); part.isValid(); ++part) {
    part->calcPressure(density_0);
  }
}

/**
 * Resets density/energy rates and accelerations on owned particles, then computes pairwise SPH interactions.
 * @param sphSystem AutoPas container holding the simulation particles.
 * @param densityForceFunctor Pairwise SPH interaction functor.
 */
inline void calculateDensityForce(AutoPasContainer &sphSystem, DensityForceFunctor<SPHParticle> &densityForceFunctor) {
  AUTOPAS_OPENMP(parallel)
  for (auto part = sphSystem.begin(autopas::IteratorBehavior::owned); part.isValid(); ++part) {
    part->setDensityDot(0.);
    part->setAcceleration(std::array<double, 3>{0., 0., 0.});
    part->setEngDot(0.);
  }
  sphSystem.computeInteractions(&densityForceFunctor);
}

/**
 * Adds a uniform external acceleration (such as gravity and time-dependent forces) to all owned particles.
 * @param sphSystem AutoPas container holding the simulation particles.
 * @param externalForce 3D external acceleration vector.
 */
inline void addExternalForce(AutoPasContainer &sphSystem, const std::array<double, 3> &externalForce) {
  AUTOPAS_OPENMP(parallel)
  for (auto part = sphSystem.begin(autopas::IteratorBehavior::owned); part.isValid(); ++part) {
    part->addAcceleration(externalForce);
  }
}

/**
 * Mirrors a particle's 1D position and negates its velocity if it lies within `cutoff` of a domain wall.
 * @param pos Current pos along one dimension, updated to the reflected ghost coordinate if near a wall.
 * @param vel Current velocity component along one dimension, negated if reflected.
 * @param boxMin Lower domain boundary along this dimension.
 * @param boxMax Upper domain boundary along this dimension.
 * @param cutoff Distance threshold from a wall within which a ghost particle is created.
 * @param boundarySpacing Additional outward displacement applied to the reflected ghost position.
 * @return True if the particle is within `cutoff` of either wall in this dimension, false otherwise.
 */
inline bool calculateGhostPosVel(double &pos, double &vel, double boxMin, double boxMax, double cutoff,
                                 double boundarySpacing) {
  // If the particle is close enough to a boundary, it returns true and
  // calculates the position and velocity of the ghost particle in 1 dimension.
  double min_d = pos - boxMin;
  double max_d = boxMax - pos;

  if (min_d < cutoff) {
    pos = boxMin - min_d - boundarySpacing;
    vel = -vel;
    return true;
  } else if (max_d < cutoff) {
    pos = boxMax + max_d + boundarySpacing;
    vel = -vel;
    return true;
  }
  return false;
}

/**
 * Reflects a particle along one dimension and appends the resulting ghost position and velocity if triggered.
 * @param dim Coordinate dimension index (`0`, `1`, or `2`).
 * @param cutoff Distance threshold from a domain wall.
 * @param boundarySpacing Additional outward displacement applied to the reflected ghost position.
 * @param boxMin Minimum corner coordinates of the simulation domain.
 * @param boxMax Maximum corner coordinates of the simulation domain.
 * @param positions List of generated positions for the current particle (index `0` is the original particle).
 * @param velocities List of generated velocities for the current particle (index `0` is the original particle).
 * @param newPos Position buffer updated along `dim` and appended when a ghost is created.
 * @param newVel Velocity buffer updated along `dim` and appended when a ghost is created.
 * @return True if a new ghost position/velocity pair was appended, false otherwise.
 */
inline bool addGhostPosVel(size_t dim, double cutoff, double boundarySpacing, std::array<double, 3> &boxMin,
                           std::array<double, 3> &boxMax, std::vector<std::array<double, 3>> &positions,
                           std::vector<std::array<double, 3>> &velocities, std::array<double, 3> &newPos,
                           std::array<double, 3> &newVel) {
  double pos = positions[0][dim];
  double vel = velocities[0][dim];

  if (calculateGhostPosVel(pos, vel, boxMin[dim], boxMax[dim], cutoff, boundarySpacing)) {
    newPos[dim] = pos;
    newVel[dim] = vel;
    positions.push_back(newPos);
    velocities.push_back(newVel);
    return true;
  }
  return false;
}

/**
 * Generates mirrored ghost halo particles for owned particles within `cutoff` of domain boundaries.
 *
 * Creates 1 ghost near a single face, 3 ghosts near an edge, and 7 ghosts near a corner. Ghost particle pressures are
 * scaled by `boundaryPressure`.
 * @param sphSystem AutoPas container holding owned particles and receiving ghost halo particles.
 * @param cutoff Distance threshold from domain boundaries for ghost generation.
 * @param boundarySpacing Outward offset applied to mirrored ghost positions.
 * @param boundaryPressure Multiplier applied to the source particle's pressure for each ghost particle.
 */
inline void generateGhostParticles(AutoPasContainer &sphSystem, double cutoff, double boundarySpacing,
                                   double boundaryPressure) {
  std::array<double, 3> boxMin = sphSystem.getBoxMin();
  std::array<double, 3> boxMax = sphSystem.getBoxMax();
  std::array<double, 3> newPos, newVel;
  std::vector<SPHParticle> ghosts;

  for (auto part = sphSystem.begin(autopas::IteratorBehavior::owned); part.isValid(); ++part) {
    std::vector<std::array<double, 3>> positions = {part->getR()};
    std::vector<std::array<double, 3>> velocities = {part->getV()};

    // Checks if the particle is close to a boundary in each dimension and creates 1 ghost if it is within cutoff
    // distance of 1 wall; creates 3 ghosts in case it is close to 2 walls; and 7 ghosts if it is close to 3 walls.
    for (size_t dim1 = 0; dim1 < 3; dim1++) {
      newPos = positions[0];
      newVel = velocities[0];
      if (addGhostPosVel(dim1, cutoff, boundarySpacing, boxMin, boxMax, positions, velocities, newPos, newVel)) {
        for (size_t dim2 = dim1 + 1; dim2 < 3; dim2++) {
          if (addGhostPosVel(dim2, cutoff, boundarySpacing, boxMin, boxMax, positions, velocities, newPos, newVel)) {
            if (dim2 == 1) {
              size_t dim3 = 2;
              addGhostPosVel(dim3, cutoff, boundarySpacing, boxMin, boxMax, positions, velocities, newPos, newVel);
              newPos = positions[1];
              newVel = velocities[1];
            }
          }
        }
      }
    }
    for (size_t i = 1; i < positions.size(); ++i) {
      SPHParticle ghost = *part;
      ghost.setR(positions[i]);
      ghost.setV(velocities[i]);
      ghost.setPressure(part->getPressure() * boundaryPressure);
      ghost.setIsGhost(true);
      ghosts.push_back(ghost);
    }
  }
  for (auto &g : ghosts) {
    sphSystem.addHaloParticle(g);
  }
}

/**
 * Reflects particles that left the simulation domain during `updateContainer()` back inside and re-adds them.
 * @param sphSystem AutoPas container receiving the reflected particles.
 * @param invalidParticles Particles returned by `sphSystem.updateContainer()` as having left the domain.
 */
inline void addEnteringParticles(AutoPasContainer &sphSystem, std::vector<SPHParticle> &invalidParticles) {
  std::array<double, 3> boxMin = sphSystem.getBoxMin();
  std::array<double, 3> boxMax = sphSystem.getBoxMax();

  for (auto &p : invalidParticles) {
    auto pos = p.getR();
    auto vel = p.getV();
    for (size_t dim = 0; dim < 3; dim++) {
      if (pos[dim] < boxMin[dim]) {
        pos[dim] = std::min(std::nextafter(boxMax[dim], -1), boxMin[dim] + (boxMin[dim] - pos[dim]));
        vel[dim] *= -1;
      } else if (pos[dim] >= boxMax[dim]) {
        pos[dim] = std::max(boxMin[dim], boxMax[dim] - (pos[dim] - boxMax[dim]));
        vel[dim] *= -1;
      }
    }
    p.setR(pos);
    p.setV(vel);
    sphSystem.addParticle(p);
  }
}
