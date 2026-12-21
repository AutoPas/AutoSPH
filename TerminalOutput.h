/**
 * @file TerminalOutput.h
 * Provides a terminal progress bar adapted from AutoPas's md-flexible example.
 */

/*
 * The functions getTerminalWidth and printProgress
 * were taken from AutoPas/examples/md-flexible/src/Simulation.cpp
 */

#pragma once

#include <sys/ioctl.h>
#include <unistd.h>

#include <iostream>
#include <string>

/**
 * Renders an ASCII progress bar scaled to the current terminal width.
 */
class TerminalOutput {
 private:
  /**
   * Cached terminal width in characters.
   */
  size_t terminalWidth;
  /**
   * Controls whether the progress bar is printed to `stdout`.
   */
  bool showProgressBar;

 public:
  /**
   * Initializes terminal width detection and enables the progress bar by default.
   */
  TerminalOutput() {
    terminalWidth = getTerminalWidth();
    showProgressBar = true;
  }

  /**
   * Enables or disables printing of the progress bar.
   * @param value True to show the progress bar, false to suppress it.
   */
  void setShowProgressBarValue(bool value) { showProgressBar = value; }

  /**
   * Detects the current terminal width in columns.
   *
   * Queries `ioctl(..., TIOCGWINSZ, ...)` on standard file descriptors, falls back to the `COLUMNS` environment
   * variable, and defaults to `80` if neither succeeds.
   * @return Detected terminal width in columns.
   */
  size_t getTerminalWidth() {
    size_t terminalWidth = 0;
    // test all std pipes to get the current terminal width
    for (auto fd : {STDOUT_FILENO, STDIN_FILENO, STDERR_FILENO}) {
      if (isatty(fd)) {
        struct winsize w {};
        ioctl(fd, TIOCGWINSZ, &w);
        terminalWidth = w.ws_col;
        break;
      }
    }

    // if width is still zero try the environment variable COLUMNS
    if (terminalWidth == 0) {
      if (auto *terminalWidthCharArr = std::getenv("COLUMNS")) {
        // this pointer could be used to detect parsing errors via terminalWidthCharArr == end
        // but since we have a fallback further down we are ok if this fails silently.
        char *end{};
        terminalWidth = std::strtol(terminalWidthCharArr, &end, 10);
      }
    }

    // if all of the above fail fall back to a fixed width
    if (terminalWidth == 0) {
      // this seems to be the default width in most terminal windows
      terminalWidth = 80;
    }

    return terminalWidth;
  }

  /**
   * Prints or updates the progress bar for the current simulation iteration.
   *
   * Automatically disables the progress bar and emits a warning if the detected terminal width is too small.
   * @param iterationProgress Current completed iteration count.
   * @param maxIterations Total expected number of iterations.
   */
  void printProgress(size_t iterationProgress, size_t maxIterations) {
    if (not showProgressBar) {
      return;
    }

    // percentage of iterations complete
    const double fractionDone = static_cast<double>(iterationProgress) / static_cast<double>(maxIterations);

    // length of the number of maxIterations
    const int numCharsOfMaxIterations = static_cast<int>(std::to_string(maxIterations).size());

    // trailing information string
    std::stringstream info;
    info << std::setw(3) << std::round(fractionDone * 100) << "% " << std::setw(numCharsOfMaxIterations)
         << iterationProgress << "/";
    info << maxIterations;

    // actual progress bar
    std::stringstream progressbar;
    progressbar << "[";

    // the bar should fill the terminal window so subtract everything else (-2 for "] ")
    const int maxBarWidth = static_cast<int>(terminalWidth - info.str().size() - progressbar.str().size() - 2ul);
    // sanity check for underflow
    if (maxBarWidth > terminalWidth) {
      std::cerr << "Warning! Terminal width appears to be too small or could not be read. Disabling progress bar."
                << std::endl;
      setShowProgressBarValue(false);
      return;
    }
    const auto barWidth =
        std::max(std::min(static_cast<decltype(maxBarWidth)>(maxBarWidth * (fractionDone)), maxBarWidth), 1);
    // don't print arrow tip if >= 100%
    if (iterationProgress >= maxIterations) {
      progressbar << std::string(barWidth, '=');
    } else {
      progressbar << std::string(barWidth - 1, '=') << '>' << std::string(maxBarWidth - barWidth, ' ');
    }
    progressbar << "] ";
    // clear current line (=delete previous progress bar)
    std::cout << std::string(terminalWidth, '\r');
    // print everything
    if (iterationProgress >= maxIterations) {
      std::cout << progressbar.str() << info.str() << std::endl;
    } else {
      std::cout << progressbar.str() << info.str() << std::flush;
    }
  }
};
