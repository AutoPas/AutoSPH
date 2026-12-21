/**
 * @file SimpleVtkWriter.h
 * Provides ASCII VTK/PVTU output for ParaView and CSV output for SPH-interpolated probe data.
 */

#pragma once

#include <sys/stat.h>

#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

#include "SPHParticle.h"
#include "autopas/AutoPas.h"

namespace fs = std::filesystem;
/**
 * Convenience alias for the particle type written by SimpleVtkWriter.
 */
using ParticleType = SPHParticle;

/**
 * Writes particle states, domain bounds, and interpolated probe measurements to disk.
 *
 * Output is placed under `<outputFolder>/<sessionName>/`, containing:
 * - `data/<sessionName>_Particles_0_<iter>.vtu` and `<sessionName>_Particles_<iter>.pvtu`
 * - `data/<sessionName>_Ranks_0_<iter>.vtu` and `<sessionName>_Ranks_<iter>.pvtu`
 * - `<sessionName>_probes.csv`
 * - `<sessionName>.yaml` (copy of the input configuration, if provided)
 */
class SimpleVtkWriter {
 public:
  /**
   * Initializes the output directory structure, creates the probe CSV header, and copies the config file.
   * @param sessionName Name prefix for the session directory and generated files.
   * @param outputFolder Root directory in which the session directory is created.
   * @param maxDigits Number of digits used to zero-pad iteration indices in filenames.
   * @param num_probes Number of probe positions to create CSV columns for.
   * @param configPath Optional path to the input YAML config file to back up in the session folder.
   */
  SimpleVtkWriter(std::string sessionName, std::string outputFolder, int maxDigits, size_t num_probes,
                  const std::string &configPath = "")
      : _sessionName(std::move(sessionName)), _outputFolder(std::move(outputFolder)), _maxDigits(maxDigits) {
    _sessionFolderPath = _outputFolder + "/" + _sessionName + "/";
    _dataFolderPath = _sessionFolderPath + "data/";

    tryCreateFolder(_outputFolder, "./");
    tryCreateFolder(_sessionName, _outputFolder);
    tryCreateFolder("data", _sessionFolderPath);

    _csvPath = _sessionFolderPath + _sessionName + "_probes.csv";
    initializeProbeFile(num_probes);

    if (!configPath.empty() && fs::exists(configPath)) {
      std::string destConfigPath = _sessionFolderPath + _sessionName + ".yaml";
      try {
        fs::copy_file(configPath, destConfigPath, fs::copy_options::overwrite_existing);
      } catch (const fs::filesystem_error &e) {
        AutoPasLog(WARN, "Failed to copy config file to output folder");
      }
    }
  }

  /**
   * Writes both particle VTK files and domain subdivision VTK files for the current time step.
   * @param currentIteration Simulation iteration index used in output filenames.
   * @param autoPasContainer AutoPas container holding the particles to export.
   * @param boxMin Minimum corner coordinates of the simulation domain.
   * @param boxMax Maximum corner coordinates of the simulation domain.
   * @param iterator AutoPas iterator behavior selecting which particles are written (defaults to owned).
   */
  void recordTimestep(size_t currentIteration, const autopas::AutoPas<ParticleType> &autoPasContainer,
                      const std::array<double, 3> &boxMin, const std::array<double, 3> &boxMax,
                      const autopas::IteratorBehavior iterator = autopas::IteratorBehavior::owned) const {
    recordParticleStates(currentIteration, autoPasContainer, iterator);
    recordDomainSubdivision(currentIteration, boxMin, boxMax);
  }

  /**
   * Appends one row of SPH-interpolated field measurements at all probe locations to the probe CSV file.
   * @param iteration Current simulation iteration index.
   * @param simTime Current simulated physical time.
   * @param fileStep Output snapshot index matching the VTK sequence.
   * @param cutoff Region search cutoff radius around each probe.
   * @param smoothingLength Kernel smoothing length used for interpolation.
   * @param container AutoPas container holding the particles to sample.
   * @param probes List of 3D probe coordinates.
   */
  void recordProbes(size_t iteration, double simTime, size_t fileStep, double cutoff, double smoothingLength,
                    const autopas::AutoPas<ParticleType> &container, const std::vector<std::array<double, 3>> &probes) {
    std::ofstream csv(_csvPath, std::ios::app);
    if (!csv.is_open()) return;

    size_t id = 1;

    csv << iteration << "," << simTime << "," << fileStep;

    for (const auto &probe : probes) {
      double probeDensity = 0.0;
      double probePressure = 0.0;
      std::array<double, 3> probeVel = {0.0, 0.0, 0.0};
      std::array<double, 3> probeForce = {0.0, 0.0, 0.0};

      probeMeasurement(container, probe, cutoff, smoothingLength, probeVel, probeForce, probeDensity, probePressure);

      csv << "," << probe[0] << "," << probe[1] << "," << probe[2] << "," << probeVel[0] << "," << probeVel[1] << ","
          << probeVel[2] << "," << probeForce[0] << "," << probeForce[1] << "," << probeForce[2] << "," << probeDensity
          << "," << probePressure;
    }

    csv << "\n";
  }

 private:
  /**
   * Session name used as prefix for generated files and subdirectories.
   */
  std::string _sessionName;
  /**
   * Root output directory path.
   */
  std::string _outputFolder;
  /**
   * Path to `<outputFolder>/<sessionName>/`.
   */
  std::string _sessionFolderPath;
  /**
   * Path to `<outputFolder>/<sessionName>/data/`.
   */
  std::string _dataFolderPath;
  /**
   * Full path to `<sessionName>_probes.csv`.
   */
  std::string _csvPath;
  /**
   * Digit width for zero-padded iteration indices.
   */
  int _maxDigits;

  /**
   * Attempts to create a directory with permissions `0777` if it does not already exist.
   * @param name Name of the directory to create.
   * @param location Parent directory path.
   */
  static void tryCreateFolder(const std::string &name, const std::string &location) {
    std::string path = location + "/" + name;
    mkdir(path.c_str(), 0777);
  }

  /**
   * Creates or overwrites the probe CSV file and writes its column header row.
   * @param num_probes Number of probes to allocate columns for.
   */
  void initializeProbeFile(size_t num_probes) {
    std::ofstream csv(_csvPath, std::ios::out);
    if (csv.is_open()) {
      csv << "iteration,time,file_step";
      for (size_t id = 0; id < num_probes; ++id) {
        csv << ",x_" << id << ",y_" << id << ",z_" << id << ",v_x_" << id << ",v_y_" << id << ",v_z_" << id << ",f_x_"
            << id << ",f_y_" << id << ",f_z_" << id << ",density_" << id << ",pressure_" << id;
      }
      csv << "\n";
    } else {
      AutoPasLog(WARN, "Failed to initialize probe CSV file: {}", _csvPath);
    }
  }

  /**
   * Builds the `.vtu` file path for rank 0 into the provided output string stream.
   * @param tag Dataset tag (e.g., `"Particles"` or `"Ranks"`).
   * @param iteration Simulation iteration index.
   * @param stream Output stream receiving the formatted file path.
   */
  void generateFilename(const std::string &tag, size_t iteration, std::ostringstream &stream) const {
    stream << _dataFolderPath << _sessionName << "_" << tag << "_0_" << std::setfill('0') << std::setw(_maxDigits)
           << iteration << ".vtu";
  }

  /**
   * Writes a ParaView `.pvtu` header file referencing the rank-0 `.vtu` piece.
   * @param tag Dataset tag (e.g., `"Particles"` or `"Ranks"`).
   * @param iteration Simulation iteration index.
   * @param isParticle True for particle point-data headers, false for domain-cell headers.
   */
  void createPvtuHeader(const std::string &tag, size_t iteration, bool isParticle) const {
    std::ostringstream filename;
    filename << _sessionFolderPath << _sessionName << "_" << tag << "_" << std::setfill('0') << std::setw(_maxDigits)
             << iteration << ".pvtu";

    std::ofstream file(filename.str(), std::ios::out | std::ios::binary);
    if (!file.is_open()) return;

    file << "<?xml version=\"1.0\" encoding=\"UTF-8\" standalone=\"no\" ?>\n"
         << "<VTKFile byte_order=\"LittleEndian\" type=\"PUnstructuredGrid\" version=\"0.1\">\n"
         << "  <PUnstructuredGrid GhostLevel=\"0\">\n";

    if (isParticle) {
      file << "    <PPointData>\n"
           << "      <PDataArray Name=\"velocities\" NumberOfComponents=\"3\" format=\"ascii\" type=\"Float32\"/>\n"
           << "      <PDataArray Name=\"forces\" NumberOfComponents=\"3\" format=\"ascii\" type=\"Float32\"/>\n"
           << "      <PDataArray Name=\"ids\" NumberOfComponents=\"1\" format=\"ascii\" type=\"Int32\"/>\n"
           << "      <PDataArray Name=\"density\" NumberOfComponents=\"1\" format=\"ascii\" type=\"Float32\"/>\n"
           << "      <PDataArray Name=\"mass\" NumberOfComponents=\"1\" format=\"ascii\" type=\"Float32\"/>\n"
           << "      <PDataArray Name=\"pressure\" NumberOfComponents=\"1\" format=\"ascii\" type=\"Float32\"/>\n"
           << "    </PPointData>\n"
           << "    <PPoints><PDataArray Name=\"positions\" NumberOfComponents=\"3\" format=\"ascii\" "
              "type=\"Float32\"/></PPoints>\n";
    } else {
      file << "    <PCellData><PDataArray type=\"Int32\" Name=\"Rank\" /></PCellData>\n"
           << "    <PPoints><DataArray NumberOfComponents=\"3\" format=\"ascii\" "
              "type=\"Float32\"></DataArray></PPoints>\n";
    }

    file << "    <Piece Source=\"./data/" << _sessionName << "_" << tag << "_0_" << std::setfill('0')
         << std::setw(_maxDigits) << iteration << ".vtu\"/>\n"
         << "  </PUnstructuredGrid>\n</VTKFile>\n";
  }

  /**
   * Serializes particle velocities, forces, IDs, density, mass, pressure, and positions to a `.vtu` file.
   * @note The `forces` array reads `p->getF()` from `autopas::ParticleBaseFP64` rather than `p->getAcceleration()`.
   * @note The `pressure` array adds a `+100000.0` atmospheric offset, whereas probe CSV output records gauge pressure.
   * @param iteration Simulation iteration index.
   * @param container AutoPas container holding the particles.
   * @param iterator AutoPas iterator behavior selecting which particles to export.
   */
  void recordParticleStates(size_t iteration, const autopas::AutoPas<ParticleType> &container,
                            autopas::IteratorBehavior iterator) const {
    createPvtuHeader("Particles", iteration, true);

    std::ostringstream filename;
    generateFilename("Particles", iteration, filename);

    std::ofstream file(filename.str(), std::ios::out | std::ios::binary);
    if (!file.is_open()) throw std::runtime_error("Failed to open particle file");

    size_t numParticles = container.getNumberOfParticles(iterator);

    file << "<?xml version=\"1.0\" encoding=\"UTF-8\" standalone=\"no\" ?>\n"
         << "<VTKFile byte_order=\"LittleEndian\" type=\"UnstructuredGrid\" version=\"0.1\">\n"
         << "  <UnstructuredGrid>\n"
         << "    <Piece NumberOfCells=\"0\" NumberOfPoints=\"" << numParticles << "\">\n"
         << "      <PointData>\n";

    file << "        <DataArray Name=\"velocities\" NumberOfComponents=\"3\" format=\"ascii\" type=\"Float32\">\n";
    for (auto p = container.begin(iterator); p.isValid(); ++p) {
      auto v = p->getV();
      file << "        " << v[0] << " " << v[1] << " " << v[2] << "\n";
    }
    file << "        </DataArray>\n";

    file << "        <DataArray Name=\"forces\" NumberOfComponents=\"3\" format=\"ascii\" type=\"Float32\">\n";
    for (auto p = container.begin(iterator); p.isValid(); ++p) {
      auto f = p->getF();
      file << "        " << f[0] << " " << f[1] << " " << f[2] << "\n";
    }
    file << "        </DataArray>\n";

    file << "        <DataArray Name=\"ids\" NumberOfComponents=\"1\" format=\"ascii\" type=\"Int32\">\n";
    for (auto p = container.begin(iterator); p.isValid(); ++p) {
      file << "        " << p->getID() << "\n";
    }
    file << "        </DataArray>\n";

    file << "        <DataArray Name=\"density\" NumberOfComponents=\"1\" format=\"ascii\" type=\"Float32\">\n";
    for (auto p = container.begin(iterator); p.isValid(); ++p) {
      file << "        " << p->getDensity() << "\n";
    }
    file << "        </DataArray>\n";

    file << "        <DataArray Name=\"mass\" NumberOfComponents=\"1\" format=\"ascii\" type=\"Float32\">\n";
    for (auto p = container.begin(iterator); p.isValid(); ++p) {
      file << "        " << p->getMass() << "\n";
    }
    file << "        </DataArray>\n";

    file << "        <DataArray Name=\"pressure\" NumberOfComponents=\"1\" format=\"ascii\" type=\"Float32\">\n";
    for (auto p = container.begin(iterator); p.isValid(); ++p) {
      file << "        " << p->getPressure() + 100000.0 << "\n";
    }
    file << "        </DataArray>\n";

    file << "      </PointData>\n<CellData/>\n<Points>\n"
         << "        <DataArray Name=\"positions\" NumberOfComponents=\"3\" format=\"ascii\" type=\"Float32\">\n";

    const auto boxMax = container.getBoxMax();
    for (auto p = container.begin(iterator); p.isValid(); ++p) {
      auto pos = p->getR();
      file << "        ";
      for (int d = 0; d < 3; ++d) {
        if (boxMax[d] - pos[d] < 0.1) {
          // Quick fallback to high-precision formatting if near border
          file << std::setprecision(16) << pos[d] << std::setprecision(6) << " ";
        } else {
          file << pos[d] << " ";
        }
      }
      file << "\n";
    }

    file << "        </DataArray>\n      </Points>\n"
         << "      <Cells><DataArray Name=\"types\" NumberOfComponents=\"0\" format=\"ascii\" "
            "type=\"Float32\"/></Cells>\n"
         << "    </Piece>\n  </UnstructuredGrid>\n</VTKFile>\n";
  }

  /**
   * Serializes the simulation domain bounding box as a single rank-0 voxel cell (VTK type 11).
   * @param iteration Simulation iteration index.
   * @param boxMin Minimum corner coordinates of the domain.
   * @param boxMax Maximum corner coordinates of the domain.
   */
  void recordDomainSubdivision(size_t iteration, const std::array<double, 3> &boxMin,
                               const std::array<double, 3> &boxMax) const {
    createPvtuHeader("Ranks", iteration, false);

    std::ostringstream filename;
    generateFilename("Ranks", iteration, filename);

    std::ofstream file(filename.str(), std::ios::out | std::ios::binary);
    if (!file.is_open()) return;

    file << "<?xml version=\"1.0\" encoding=\"UTF-8\" standalone=\"no\" ?>\n"
         << "<VTKFile byte_order=\"LittleEndian\" type=\"UnstructuredGrid\" version=\"0.1\">\n"
         << "  <UnstructuredGrid>\n"
         << "    <Piece NumberOfPoints=\"8\" NumberOfCells=\"1\">\n"
         << "      <CellData>\n"
         << "        <DataArray type=\"Int32\" Name=\"Rank\" format=\"ascii\">\n          0\n        </DataArray>\n"
         << "      </CellData>\n"
         << "      <Points>\n"
         << "        <DataArray type=\"Float32\" NumberOfComponents=\"3\" format=\"ascii\">\n"
         << "          " << boxMin[0] << " " << boxMin[1] << " " << boxMin[2] << "\n"
         << "          " << boxMin[0] << " " << boxMin[1] << " " << boxMax[2] << "\n"
         << "          " << boxMin[0] << " " << boxMax[1] << " " << boxMin[2] << "\n"
         << "          " << boxMin[0] << " " << boxMax[1] << " " << boxMax[2] << "\n"
         << "          " << boxMax[0] << " " << boxMin[1] << " " << boxMin[2] << "\n"
         << "          " << boxMax[0] << " " << boxMin[1] << " " << boxMax[2] << "\n"
         << "          " << boxMax[0] << " " << boxMax[1] << " " << boxMin[2] << "\n"
         << "          " << boxMax[0] << " " << boxMax[1] << " " << boxMax[2] << "\n"
         << "        </DataArray>\n"
         << "      </Points>\n"
         << "      <Cells>\n"
         << "        <DataArray type=\"Int32\" Name=\"connectivity\" format=\"ascii\">\n          0 1 2 3 4 5 6 7\n    "
            "    </DataArray>\n"
         << "        <DataArray type=\"Int32\" Name=\"offsets\" format=\"ascii\">\n          8\n        </DataArray>\n"
         << "        <DataArray type=\"UInt8\" Name=\"types\" format=\"ascii\">\n          11\n        </DataArray>\n"
         << "      </Cells>\n    </Piece>\n  </UnstructuredGrid>\n</VTKFile>\n";
  }

  /**
   * Computes SPH kernel-weighted interpolated quantities at a probe position.
   *
   * Accumulates velocity, acceleration (written to the `force` output parameter), density, and pressure over all
   * particles within the axis-aligned region `[pos - cutoff, pos + cutoff]` weighted by \f$W(\mathbf{dr}, h) m /
   * \rho\f$.
   * @param container AutoPas container holding the particles to interpolate from.
   * @param pos 3D probe position.
   * @param cutoff Half-width of the region iterator box around `pos`.
   * @param smoothingLength Smoothing length passed to SPHKernels::W().
   * @param vel Output parameter accumulating interpolated velocity.
   * @param force Output parameter accumulating interpolated acceleration.
   * @param density Output parameter accumulating interpolated density.
   * @param pressure Output parameter accumulating interpolated pressure.
   */
  void probeMeasurement(const autopas::AutoPas<ParticleType> &container, std::array<double, 3> pos, const double cutoff,
                        const double smoothingLength, std::array<double, 3> &vel, std::array<double, 3> &force,
                        double &density, double &pressure) {
    using namespace autopas::utils::ArrayMath::literals;

    const std::array<double, 3> lowCorner = pos - cutoff;
    const std::array<double, 3> highCorner = pos + cutoff;
    for (auto part = container.getRegionIterator(lowCorner, highCorner); part.isValid(); ++part) {
      const std::array<double, 3> dr = pos - part->getR();
      const double W = SPHKernels::W(dr, smoothingLength);
      if (W > 0) {
        const double scale = W * part->getMass() / part->getDensity();
        vel += part->getV() * scale;
        force += part->getAcceleration() * scale;
        density += scale * part->getDensity();
        pressure += scale * part->getPressure();
      }
    }
  }
};
