/**
 * @file SPHKernels.h
 * Defines the 3D smoothing kernel function and its gradient for SPH simulations.
 */

#pragma once

#include <algorithm>
#include <array>
#include <cmath>

#include "autopas/utils/ArrayMath.h"

/**
 * Defines a 3D cubic-spline smoothing kernel function and its spatial gradient for SPH simulations.
 *
 * The compact support radius of the kernel is \f$H = \text{kernelSupportRadius} \cdot h\f$, where \f$h\f$ is the
 * particle smoothing length.
 */
class SPHKernels {
  /**
   * Mathematical constant \f$\pi\f$.
   */
  static constexpr double pi = M_PI;  // atan(1.0) * 4.0;
  /**
   * Ratio of the full kernel support radius \f$H\f$ to the smoothing length \f$h\f$.
   */
  static constexpr double kernelSupportRadius = 2.5;
  // const double C_CFL = 0.3;
 public:
  /**
   * Gets the kernel support radius multiplier relative to the smoothing length.
   * @return The kernel support radius factor (`2.5`).
   */
  static inline double getKernelSupportRadius() { return kernelSupportRadius; }

  /**
   * Evaluates the 3D smoothing kernel function \f$W(\mathbf{dr}, h)\f$.
   * @param dr Distance vector between two particles.
   * @param h Smoothing length. The full support radius is `kernelSupportRadius * h`.
   * @return Value of the kernel function at `dr`, or `0.0` outside the support radius.
   */
  static inline double W(const std::array<double, 3> &dr, const double h) {
    const double dr2 = autopas::utils::ArrayMath::dot(dr, dr);
    return W(dr2, h);
  }

  /**
   * Evaluates the 3D smoothing kernel function \f$W(r, h)\f$ from a squared distance.
   *
   * Uses the piecewise cubic spline (normalized with \f$16 / (\pi H^3)\f$ for 3D) over \f$s = r / H \in [0, 1)\f$:
   * \f[
   * W(r, h) = \frac{16}{\pi H^3} \left[(1 - s)^3 - 4\max(0, 0.5 - s)^3\right].
   * \f]
   * @param dr2 Squared Euclidean distance between two particles.
   * @param h Smoothing length. The full support radius is `kernelSupportRadius * h`.
   * @return Value of the kernel function, or `0.0` when \f$dr2 \ge H^2\f$.
   */
  static inline double W(const double dr2, const double h) {
    const double H = kernelSupportRadius * h;
    if (dr2 < H * H) {
      const double s = sqrt(dr2) / H;  // sqrt(dr * dr) / H;
      const double s1 = 1.0 - s;       // (1.0 - s < 0) ? 0 : 1.0 - s;
      const double s2 = std::max(0., 0.5 - s);
      double r_value = (s1 * s1 * s1) - 4.0 * (s2 * s2 * s2);  //  pow(s1, 3) - 4.0 * pow(s2, 3);
      // if # of dimension == 3
      r_value *= 16.0 / pi / (H * H * H);
      return r_value;
    } else {
      return 0.;
    }
  }

  /**
   * Returns the number of floating-point operations for one full kernel evaluation.
   * @todo This function is currently declared without an implementation.
   * @return FLOPs for one full calculation of the kernel.
   */
  static unsigned long getFlopsW();

  /**
   * Evaluates the spatial gradient \f$\nabla W(\mathbf{dr}, h)\f$ of the 3D smoothing kernel function.
   *
   * Includes a small softening term `1.0e-6 * h` in the denominator to avoid division by zero at `dr = 0`.
   * @param dr Distance vector between two particles.
   * @param h Smoothing length. The full support radius is `kernelSupportRadius * h`.
   * @return Gradient vector of `W` evaluated at `dr` and `h`.
   */
  static inline std::array<double, 3> gradW(const std::array<double, 3> &dr, const double h) {
    using namespace autopas::utils::ArrayMath::literals;

    const double H = kernelSupportRadius * h;
    const double drabs = autopas::utils::ArrayMath::L2Norm(dr);
    const double s = drabs / H;  // sqrt(dr * dr) / H;
    const double s1 = (1.0 - s < 0) ? 0 : 1.0 - s;
    const double s2 = (0.5 - s < 0) ? 0 : 0.5 - s;
    double r_value = -3.0 * (s1 * s1) + 12.0 * (s2 * s2);  // - 3.0 * pow(s1, 2) + 12.0 * pow(s2, 2);
    // if # of dimension == 3
    r_value *= 16.0 / pi / (H * H * H);
    const double scale = r_value / (drabs * H + 1.0e-6 * h);
    return dr * scale;  // dr * r_value / (sqrt(dr * dr) * H + 1.0e-6 * h);
  }
};
