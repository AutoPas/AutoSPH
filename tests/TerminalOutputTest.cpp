#include <gtest/gtest.h>

#include <iostream>
#include <sstream>
#include <string>

#include "TerminalOutput.h"

namespace {

TEST(TerminalOutputTest, GetTerminalWidthReturnsPositiveValue) {
  TerminalOutput output;
  EXPECT_GT(output.getTerminalWidth(), 0u);
}

TEST(TerminalOutputTest, PrintProgressProducesNoOutputWhenDisabled) {
  TerminalOutput output;
  output.setShowProgressBarValue(false);

  std::ostringstream captured;
  auto *oldBuf = std::cout.rdbuf(captured.rdbuf());
  output.printProgress(5, 10);
  std::cout.rdbuf(oldBuf);

  EXPECT_TRUE(captured.str().empty());
}

TEST(TerminalOutputTest, PrintProgressWritesPercentageWhenEnabled) {
  TerminalOutput output;
  output.setShowProgressBarValue(true);

  std::ostringstream captured;
  auto *oldBuf = std::cout.rdbuf(captured.rdbuf());
  output.printProgress(10, 10);
  std::cout.rdbuf(oldBuf);

  const std::string text = captured.str();
  EXPECT_NE(text.find("100%"), std::string::npos);
  EXPECT_NE(text.find("10/10"), std::string::npos);
}

}  // namespace
