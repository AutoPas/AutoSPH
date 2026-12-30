/**
 * @file main.cpp
 * Entry point and time-integration loop for the AutoSPH simulator.
 */

#include <mpi.h>

#include <array>
#include <iostream>

#include "DensityForceFunctor.h"
#include "SPHConfig.h"
#include "SPHParticle.h"
#include "SimpleVtkWriter.h"
#include "SimulationHelpers.h"
#include "TerminalOutput.h"
#include "autopas/AutoPas.h"
#include "autopas/utils/ArrayMath.h"

/**
 * Simple alias for the simulation particle type.
 */
using Particle = SPHParticle;

/**
 * Runs the AutoSPH simulation from a YAML configuration file.
 *
 * Expects one command-line argument specifying the path to a YAML configuration file. Configures allowed AutoPas
 * containers and the AoS data layout, initializes particles and pressure, executes the Velocity Verlet time-stepping
 * loop with boundary/ghost handling and time-dependent external forces, and writes VTK and probe outputs at the
 * configured interval.
 * @param argc Number of command-line arguments.
 * @param argv Command-line argument vector (`argv[1]` must be the path to the YAML configuration file).
 * @return `0` on successful completion, `1` on missing CLI argument or YAML parsing error.
 */
int main(int argc, char *argv[]) {
  if (argc < 2) {
    std::cerr << "Usage: " << argv[0] << " <path_to_config.yaml>\n";
    return 1;
  }

  std::string configFilePath = argv[1];

  SPHConfig config;
  if (!config.loadFromFile(configFilePath)) {
    return 1;
  }

  AutoPasContainer sphSystem;
  double dt, t_end;
  int writeFreq;
  bool writeFiles;
  double cutoff, smoothingLength, density, alpha, beta, boundarySpacing, boundaryPressure;
  config.SetupContainer(sphSystem, &dt, &t_end, &writeFreq, &writeFiles, &cutoff, &smoothingLength, &density, &alpha,
                        &beta, &boundarySpacing, &boundaryPressure);

  std::set<autopas::ContainerOption> allowedContainers{autopas::ContainerOption::directSum,
                                                       autopas::ContainerOption::linkedCells,
                                                       autopas::ContainerOption::linkedCellsReferences,
                                                       autopas::ContainerOption::verletLists,
                                                       autopas::ContainerOption::verletListsCells,
                                                       autopas::ContainerOption::verletClusterLists,
                                                       autopas::ContainerOption::varVerletListsAsBuild,
                                                       autopas::ContainerOption::pairwiseVerletLists,
                                                       autopas::ContainerOption::octree};
  sphSystem.setAllowedContainers(allowedContainers);

  std::set<autopas::DataLayoutOption> allowedDataLayouts{autopas::DataLayoutOption::aos};
  sphSystem.setAllowedDataLayouts(allowedDataLayouts);

  sphSystem.init();

  std::array<double, 3> boxMin(config.getBoxMin()), boxMax(config.getBoxMax());
  std::array<double, 3> gravity = config.getGravity();
  std::array<double, 3> externalForce = gravity;
  std::vector<double> forceTimestamps = config.getForceTimestamps();
  std::vector<std::array<double, 3>> customForces = config.getCustomForces();
  std::vector<std::array<double, 3>> probes = config.getProbes();

  config.SetupParticles(sphSystem);
  InitializePressure(sphSystem, density);

  SimpleVtkWriter vtkWriter(config.getSessionName(), config.getOutputFolder(), config.getMaxDigits(), probes.size(),
                            configFilePath);
  TerminalOutput terminalOutput;

  DensityForceFunctor<Particle> densityForceFunctor(cutoff, alpha, beta);

  size_t step = 0;
  size_t force_step = 0;
  size_t fileStep = 0;
  const size_t maxIterations = static_cast<size_t>(t_end / dt);

  AutoPasLog(INFO, "Simulation started");

  for (double time = 0.; time < t_end; time += dt, ++step) {
    // eulerStep(sphSystem, dt);
    velocityVerletFirstStep(sphSystem, dt);

    auto invalidParticles = sphSystem.updateContainer();
    addEnteringParticles(sphSystem, invalidParticles);

    if (time > forceTimestamps[force_step]) {
      externalForce = autopas::utils::ArrayMath::add(gravity, customForces[force_step]);
      force_step += 1;
    }
    config.generateBoundaryParticles(sphSystem);
    updatePressure(sphSystem, density);
    generateGhostParticles(sphSystem, cutoff, boundarySpacing, boundaryPressure);
    calculateDensityForce(sphSystem, densityForceFunctor);
    addExternalForce(sphSystem, externalForce);

    velocityVerletSecondStep(sphSystem, dt);

    if (step % writeFreq == 0) {
      terminalOutput.printProgress(step, maxIterations);
      if (writeFiles) {
        vtkWriter.recordTimestep(step, sphSystem, boxMin, boxMax, autopas::IteratorBehavior::owned);
        vtkWriter.recordProbes(step, time, fileStep, cutoff, smoothingLength, sphSystem, probes);
        ++fileStep;
      }
    }
  }

  AutoPasLog(INFO, "Simulation completed");
}
