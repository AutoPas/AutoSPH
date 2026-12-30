#include <gtest/gtest.h>

#include <filesystem>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

#include "SPHKernels.h"
#include "SimpleVtkWriter.h"

namespace fs = std::filesystem;

namespace {

std::string readWholeFile(const fs::path &path) {
  std::ifstream in(path);
  std::ostringstream ss;
  ss << in.rdbuf();
  return ss.str();
}

std::vector<std::string> splitCsvLine(const std::string &line) {
  std::vector<std::string> cols;
  std::stringstream ss(line);
  std::string item;
  while (std::getline(ss, item, ',')) {
    cols.push_back(item);
  }
  return cols;
}

class SimpleVtkWriterTest : public ::testing::Test {
 protected:
  void SetUp() override {
    const auto *info = ::testing::UnitTest::GetInstance()->current_test_info();
    _tempDir = fs::temp_directory_path() / ("autosph_vtk_test_" + std::string(info->name()));
    fs::remove_all(_tempDir);
    fs::create_directories(_tempDir);
  }

  void TearDown() override { fs::remove_all(_tempDir); }

  fs::path _tempDir;
};

TEST_F(SimpleVtkWriterTest, ConstructorCreatesDirectoriesProbeCsvAndConfigBackup) {
  const fs::path configPath = _tempDir / "sample.yaml";
  {
    std::ofstream cfg(configPath);
    cfg << "session: test\n";
  }

  const fs::path outRoot = _tempDir / "output";
  SimpleVtkWriter writer("sim", outRoot.string(), 3, 2, configPath.string());

  const fs::path sessionDir = outRoot / "sim";
  EXPECT_TRUE(fs::is_directory(sessionDir));
  EXPECT_TRUE(fs::is_directory(sessionDir / "data"));
  EXPECT_TRUE(fs::is_regular_file(sessionDir / "sim.yaml"));
  EXPECT_EQ(readWholeFile(sessionDir / "sim.yaml"), "session: test\n");

  const fs::path csvPath = sessionDir / "sim_probes.csv";
  ASSERT_TRUE(fs::is_regular_file(csvPath));

  std::ifstream csv(csvPath);
  std::string header;
  ASSERT_TRUE(std::getline(csv, header));
  EXPECT_EQ(header,
            "iteration,time,file_step,"
            "x_0,y_0,z_0,v_x_0,v_y_0,v_z_0,f_x_0,f_y_0,f_z_0,density_0,pressure_0,"
            "x_1,y_1,z_1,v_x_1,v_y_1,v_z_1,f_x_1,f_y_1,f_z_1,density_1,pressure_1");
}

TEST_F(SimpleVtkWriterTest, RecordTimestepWritesParticleAndRankVtkFiles) {
  const fs::path outRoot = _tempDir / "output";
  SimpleVtkWriter writer("run", outRoot.string(), 3, 0);

  autopas::AutoPas<SPHParticle> container;
  const std::array<double, 3> boxMin{0.0, 0.0, 0.0};
  const std::array<double, 3> boxMax{1.0, 1.0, 1.0};
  container.setBoxMin(boxMin);
  container.setBoxMax(boxMax);
  container.setCutoff(0.2);
  container.setAllowedContainers({autopas::ContainerOption::directSum});
  container.setAllowedTraversals({autopas::TraversalOption::ds_sequential});
  container.setAllowedDataLayouts({autopas::DataLayoutOption::aos});
  container.init();

  SPHParticle p0({0.2, 0.3, 0.4}, {1.0, 0.0, 0.0}, 0, 0.5, 0.08, 20.0);
  p0.setDensity(1000.0);
  p0.setPressure(250.0);
  SPHParticle p1({0.6, 0.7, 0.8}, {0.0, -1.0, 0.0}, 1, 0.5, 0.08, 20.0);
  p1.setDensity(1005.0);
  p1.setPressure(500.0);
  container.addParticle(p0);
  container.addParticle(p1);

  writer.recordTimestep(7, container, boxMin, boxMax, autopas::IteratorBehavior::owned);

  const fs::path sessionDir = outRoot / "run";
  const fs::path particlesPvtu = sessionDir / "run_Particles_007.pvtu";
  const fs::path particlesVtu = sessionDir / "data" / "run_Particles_0_007.vtu";
  const fs::path ranksPvtu = sessionDir / "run_Ranks_007.pvtu";
  const fs::path ranksVtu = sessionDir / "data" / "run_Ranks_0_007.vtu";

  ASSERT_TRUE(fs::is_regular_file(particlesPvtu));
  ASSERT_TRUE(fs::is_regular_file(particlesVtu));
  ASSERT_TRUE(fs::is_regular_file(ranksPvtu));
  ASSERT_TRUE(fs::is_regular_file(ranksVtu));

  const std::string pPvtuText = readWholeFile(particlesPvtu);
  const std::string pVtuText = readWholeFile(particlesVtu);
  const std::string rVtuText = readWholeFile(ranksVtu);

  EXPECT_NE(pPvtuText.find("run_Particles_0_007.vtu"), std::string::npos);
  EXPECT_NE(pVtuText.find("NumberOfPoints=\"2\""), std::string::npos);
  EXPECT_NE(rVtuText.find("NumberOfPoints=\"8\""), std::string::npos);
}

TEST_F(SimpleVtkWriterTest, RecordProbesWritesSphInterpolatedRow) {
  const fs::path outRoot = _tempDir / "output";
  SimpleVtkWriter writer("probe_run", outRoot.string(), 2, 1);

  const double h = 0.08;
  const double cutoff = SPHKernels::getKernelSupportRadius() * h;

  autopas::AutoPas<SPHParticle> container;
  container.setBoxMin({0.0, 0.0, 0.0});
  container.setBoxMax({1.0, 1.0, 1.0});
  container.setCutoff(cutoff);
  container.setAllowedContainers({autopas::ContainerOption::directSum});
  container.setAllowedTraversals({autopas::TraversalOption::ds_sequential});
  container.setAllowedDataLayouts({autopas::DataLayoutOption::aos});
  container.init();

  const std::array<double, 3> probePos{0.5, 0.5, 0.5};
  SPHParticle p(probePos, {1.0, -2.0, 3.0}, 0, 2.0, h, 20.0);
  p.setDensity(1000.0);
  p.setPressure(400.0);
  p.setAcceleration({0.5, -10.0, 0.25});
  container.addParticle(p);

  writer.recordProbes(12, 0.12, 3, cutoff, h, container, {probePos});

  std::ifstream csv(outRoot / "probe_run" / "probe_run_probes.csv");
  std::string header;
  std::string row;
  ASSERT_TRUE(std::getline(csv, header));
  ASSERT_TRUE(std::getline(csv, row));

  const auto cols = splitCsvLine(row);
  ASSERT_EQ(cols.size(), 14u);

  const double w0 = SPHKernels::W(0.0, h);
  const double scale = w0 * 2.0 / 1000.0;

  EXPECT_EQ(cols[0], "12");
  EXPECT_NEAR(std::stod(cols[1]), 0.12, 1e-6);
  EXPECT_EQ(cols[2], "3");
  EXPECT_NEAR(std::stod(cols[3]), 0.5, 1e-6);
  EXPECT_NEAR(std::stod(cols[4]), 0.5, 1e-6);
  EXPECT_NEAR(std::stod(cols[5]), 0.5, 1e-6);
  EXPECT_NEAR(std::stod(cols[6]), 1.0 * scale, 1e-4);
  EXPECT_NEAR(std::stod(cols[7]), -2.0 * scale, 1e-4);
  EXPECT_NEAR(std::stod(cols[8]), 3.0 * scale, 1e-4);
  EXPECT_NEAR(std::stod(cols[9]), 0.5 * scale, 1e-4);
  EXPECT_NEAR(std::stod(cols[10]), -10.0 * scale, 1e-4);
  EXPECT_NEAR(std::stod(cols[11]), 0.25 * scale, 1e-4);
  EXPECT_NEAR(std::stod(cols[12]), 1000.0 * scale, 1e-2);
  EXPECT_NEAR(std::stod(cols[13]), 400.0 * scale, 1e-2);
}

}  // namespace
