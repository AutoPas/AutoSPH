#include <gtest/gtest.h>

#include <filesystem>
#include <fstream>
#include <string>

#include "SPHConfig.h"

namespace fs = std::filesystem;

namespace {

class SPHConfigTest : public ::testing::Test {
 protected:
  void SetUp() override {
    const auto *info = ::testing::UnitTest::GetInstance()->current_test_info();
    _tempDir = fs::temp_directory_path() / ("autosph_config_test_" + std::string(info->name()));
    fs::remove_all(_tempDir);
    fs::create_directories(_tempDir);
  }

  void TearDown() override { fs::remove_all(_tempDir); }

  fs::path writeYaml(const std::string &filename, const std::string &content) const {
    fs::path path = _tempDir / filename;
    std::ofstream out(path);
    out << content;
    return path;
  }

  static std::string validYamlContent() {
    return R"(output:
  output_folder: "./out"
  session_name: "unit_test"
  write_files: false

simulation:
  box_min: [0.0, 0.0, 0.0]
  box_max: [1.0, 1.0, 1.0]
  time_step: 0.01
  total_time: 1.0
  write_frequency: 0.1
  skin_cutoff_ratio: 0.2
  rebuild_frequency: 4
  num_samples: 4

forces:
  gravity: [0.0, -9.81, 0.0]
  time_dependent:
    - timestamp: 0.25
      force: [1.0, 0.0, 0.0]
    - timestamp: 0.5
      force: [-1.0, 0.0, 0.0]

particles:
  density: 1000.0
  particle_box_min: [0.0, 0.0, 0.0]
  particle_box_max: [0.5, 0.5, 0.5]
  particle_num: [2, 3, 4]
  smoothing_length: 0.05
  boundary_spacing: 0.1
  boundary_pressure: 2.0
  sound_speed: 20.0
  alpha: 1.0
  beta: 0.5

probes:
  - [0.25, 0.25, 0.25]
  - [0.75, 0.5, 0.5]
)";
  }

  fs::path _tempDir;
};

TEST_F(SPHConfigTest, LoadsValidYamlAndPopulatesGetters) {
  const auto yamlPath = writeYaml("valid.yaml", validYamlContent());

  SPHConfig config;
  ASSERT_TRUE(config.loadFromFile(yamlPath.string()));

  EXPECT_EQ(config.getOutputFolder(), "./out");
  EXPECT_EQ(config.getSessionName(), "unit_test");
  // total_time / time_step = 100 -> 3 digits
  EXPECT_EQ(config.getMaxDigits(), 3u);
  EXPECT_EQ(config.getBoxMin(), (std::array<double, 3>{0.0, 0.0, 0.0}));
  EXPECT_EQ(config.getBoxMax(), (std::array<double, 3>{1.0, 1.0, 1.0}));
  EXPECT_EQ(config.getGravity(), (std::array<double, 3>{0.0, -9.81, 0.0}));

  const auto timestamps = config.getForceTimestamps();
  const auto customForces = config.getCustomForces();
  ASSERT_EQ(timestamps.size(), 3u);  // 2 entries + sentinel
  ASSERT_EQ(customForces.size(), 3u);
  EXPECT_DOUBLE_EQ(timestamps[0], 0.25);
  EXPECT_DOUBLE_EQ(timestamps[1], 0.5);
  EXPECT_DOUBLE_EQ(timestamps[2], 1.01);
  EXPECT_EQ(customForces[0], (std::array<double, 3>{1.0, 0.0, 0.0}));
  EXPECT_EQ(customForces[1], (std::array<double, 3>{-1.0, 0.0, 0.0}));
  EXPECT_EQ(customForces[2], (std::array<double, 3>{0.0, 0.0, 0.0}));

  const auto probes = config.getProbes();
  ASSERT_EQ(probes.size(), 2u);
  EXPECT_EQ(probes[0], (std::array<double, 3>{0.25, 0.25, 0.25}));
  EXPECT_EQ(probes[1], (std::array<double, 3>{0.75, 0.5, 0.5}));
}

TEST_F(SPHConfigTest, LoadsRepositoryDamBreakYaml) {
  const fs::path damBreakPath = fs::path(AUTOSPH_SOURCE_DIR) / "input" / "dam_break.yaml";
  ASSERT_TRUE(fs::exists(damBreakPath));

  SPHConfig config;
  ASSERT_TRUE(config.loadFromFile(damBreakPath.string()));
  EXPECT_EQ(config.getSessionName(), "dam_break");
  EXPECT_EQ(config.getBoxMax(), (std::array<double, 3>{0.25, 0.25, 0.25}));
  EXPECT_EQ(config.getProbes().size(), 3u);
}

TEST_F(SPHConfigTest, ReturnsFalseOnMissingOrMalformedYaml) {
  SPHConfig config;
  EXPECT_FALSE(config.loadFromFile((_tempDir / "does_not_exist.yaml").string()));

  const auto invalidPath = writeYaml("invalid.yaml", "output:\n  session_name: [unclosed\n");
  EXPECT_FALSE(config.loadFromFile(invalidPath.string()));
}

TEST_F(SPHConfigTest, SetupContainerAppliesSimulationAndAutoPasParameters) {
  const auto yamlPath = writeYaml("container.yaml", validYamlContent());

  SPHConfig config;
  ASSERT_TRUE(config.loadFromFile(yamlPath.string()));

  AutoPasContainer sphSystem;
  double dt = 0.0;
  double tEnd = 0.0;
  int writeFreq = 0;
  bool writeFiles = true;
  double cutoff = 0.0;
  double smoothingLength = 0.0;
  double density = 0.0;
  double alpha = 0.0;
  double beta = 0.0;
  double boundarySpacing = 0.0;
  double boundaryPressure = 0.0;

  config.SetupContainer(sphSystem, &dt, &tEnd, &writeFreq, &writeFiles, &cutoff, &smoothingLength, &density, &alpha,
                        &beta, &boundarySpacing, &boundaryPressure);
  sphSystem.setAllowedContainers({autopas::ContainerOption::directSum});
  sphSystem.setAllowedTraversals({autopas::TraversalOption::ds_sequential});
  sphSystem.setAllowedDataLayouts({autopas::DataLayoutOption::aos});
  sphSystem.init();

  const double expectedCutoff = SPHKernels::getKernelSupportRadius() * 0.05;
  EXPECT_EQ(sphSystem.getBoxMin(), (std::array<double, 3>{0.0, 0.0, 0.0}));
  EXPECT_EQ(sphSystem.getBoxMax(), (std::array<double, 3>{1.0, 1.0, 1.0}));
  EXPECT_DOUBLE_EQ(sphSystem.getCutoff(), expectedCutoff);
  EXPECT_DOUBLE_EQ(sphSystem.getVerletSkin(), 0.2 * expectedCutoff);
  EXPECT_EQ(sphSystem.getVerletRebuildFrequency(), 4u);
  EXPECT_EQ(sphSystem.getNumSamples(), 4u);

  EXPECT_DOUBLE_EQ(dt, 0.01);
  EXPECT_DOUBLE_EQ(tEnd, 1.005);
  EXPECT_EQ(writeFreq, 10);
  EXPECT_FALSE(writeFiles);
  EXPECT_DOUBLE_EQ(cutoff, expectedCutoff);
  EXPECT_DOUBLE_EQ(smoothingLength, 0.05);
  EXPECT_DOUBLE_EQ(density, 1000.0);
  EXPECT_DOUBLE_EQ(alpha, 1.0);
  EXPECT_DOUBLE_EQ(beta, 0.5);
  EXPECT_DOUBLE_EQ(boundarySpacing, 0.1 * 0.05);
  EXPECT_DOUBLE_EQ(boundaryPressure, 2.0);
}

TEST_F(SPHConfigTest, SetupParticlesAndBoundaryGenerationPopulateContainer) {
  const auto yamlPath = writeYaml("particles.yaml", validYamlContent());

  SPHConfig config;
  ASSERT_TRUE(config.loadFromFile(yamlPath.string()));

  AutoPasContainer sphSystem;
  double dt, tEnd, cutoff, smoothingLength, density, alpha, beta, boundarySpacing, boundaryPressure;
  int writeFreq;
  bool writeFiles;
  config.SetupContainer(sphSystem, &dt, &tEnd, &writeFreq, &writeFiles, &cutoff, &smoothingLength, &density, &alpha,
                        &beta, &boundarySpacing, &boundaryPressure);
  sphSystem.setAllowedContainers({autopas::ContainerOption::directSum});
  sphSystem.setAllowedTraversals({autopas::TraversalOption::ds_sequential});
  sphSystem.setAllowedDataLayouts({autopas::DataLayoutOption::aos});
  sphSystem.init();

  config.SetupParticles(sphSystem);
  EXPECT_EQ(sphSystem.getNumberOfParticles(autopas::IteratorBehavior::owned), 2u * 3u * 4u);

  for (auto p = sphSystem.begin(autopas::IteratorBehavior::owned); p.isValid(); ++p) {
    const auto r = p->getR();
    for (size_t d = 0; d < 3; ++d) {
      EXPECT_GE(r[d], 0.0);
      EXPECT_LE(r[d], 1.0);
    }
    EXPECT_DOUBLE_EQ(p->getDensity(), 1000.0);
    EXPECT_DOUBLE_EQ(p->getSmoothingLength(), 0.05);
    EXPECT_DOUBLE_EQ(p->getSoundSpeed(), 20.0);
    EXPECT_GT(p->getMass(), 0.0);
    EXPECT_FALSE(p->isBoundary());
  }

  config.generateBoundaryParticles(sphSystem);
  const size_t numHalo = sphSystem.getNumberOfParticles(autopas::IteratorBehavior::halo);
  EXPECT_GT(numHalo, 8u);

  for (auto p = sphSystem.begin(autopas::IteratorBehavior::halo); p.isValid(); ++p) {
    EXPECT_TRUE(p->isBoundary());
    const auto r = p->getR();
    const bool outsideBox = (r[0] < 0.0 || r[0] > 1.0 || r[1] < 0.0 || r[1] > 1.0 || r[2] < 0.0 || r[2] > 1.0);
    EXPECT_TRUE(outsideBox);
  }
}

}  // namespace
