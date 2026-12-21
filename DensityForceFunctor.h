/**
 * @file DensityForceFunctor.h
 * Defines the pairwise AutoPas functor computing SPH density, acceleration, and energy derivatives.
 */

#pragma once

#include "SPHKernels.h"
#include "autopas/baseFunctors/PairwiseFunctor.h"

/**
 * Pairwise functor that computes SPH continuity, momentum, and energy interactions.
 *
 * Implements symmetric pressure-gradient forces combined with a Monaghan-type artificial viscosity term using the
 * smoothing kernel gradient from SPHKernels.
 * @tparam Particle_T Particle type compatible with the SPHParticle interface.
 */
template <class Particle_T>
class DensityForceFunctor : public autopas::PairwiseFunctor<Particle_T, DensityForceFunctor<Particle_T>> {
 private:
  /**
   * Interaction cutoff distance.
   */
  const double _cutoff;
  /**
   * Linear artificial viscosity coefficient.
   */
  const double _alpha;
  /**
   * Quadratic artificial viscosity coefficient.
   */
  const double _beta;

 public:
  /**
   * Constructs a DensityForceFunctor with the given interaction parameters.
   * @param cutoff Maximum interaction distance between two particles.
   * @param alpha Linear artificial viscosity coefficient.
   * @param beta Quadratic artificial viscosity coefficient.
   */
  DensityForceFunctor(double cutoff, double alpha, double beta)
      : autopas::PairwiseFunctor<Particle_T, DensityForceFunctor<Particle_T>>(cutoff),
        _cutoff{cutoff},
        _alpha{alpha},
        _beta{beta} {};

  /**
   * Gets the human-readable name of this functor.
   * @return `"SPHDensityForceFunctor"`.
   */
  virtual std::string getName() override { return "SPHDensityForceFunctor"; }

  /**
   * Indicates whether this functor should be considered during AutoPas auto-tuning.
   * @return Always true.
   */
  bool isRelevantForTuning() override { return true; }

  /**
   * Indicates whether this functor supports Newton's third law optimization.
   * @return Always true.
   */
  bool allowsNewton3() override { return true; }

  /**
   * Indicates whether this functor supports execution without Newton's third law optimization.
   * @return Always true.
   */
  bool allowsNonNewton3() override { return true; }

  /**
   * Calculates the pairwise interaction contribution of particles `i` and `j`.
   *
   * Updates the rate of change of density, hydrodynamic acceleration (including artificial viscosity when particles
   * approach each other, i.e., \f$\mathbf{dv} \cdot \mathbf{dr} < 0\f$), and rate of change of internal energy.
   * @note Uses a softening term \f$\varphi = 0.1 h_{ij}\f$ in the denominator of \f$\phi_{ij}\f$ as implemented.
   * @param i First particle of the interaction.
   * @param j Second particle of the interaction.
   * @param newton3 If true, applies the symmetric contribution to particle `j` as well.
   */
  void AoSFunctor(Particle_T &i, Particle_T &j, bool newton3 = true) override {
    using namespace autopas::utils::ArrayMath::literals;

    if (i.isDummy() or j.isDummy()) {
      return;
    }

    const std::array<double, 3> dr = i.getR() - j.getR();

    const double distance = autopas::utils::ArrayMath::L2Norm(dr);

    if (distance >= _cutoff) {
      return;
    }

    const std::array<double, 3> dv = i.getV() - j.getV();

    double dvdr = autopas::utils::ArrayMath::dot(dv, dr);

    const double rho_i = i.getDensity();
    const double rho_j = j.getDensity();
    const double mass_i = i.getMass();
    const double mass_j = j.getMass();

    const double h_ij = 0.5 * (i.getSmoothingLength() + j.getSmoothingLength());
    const double c_ij = 0.5 * (i.getSoundSpeed() + j.getSoundSpeed());
    const double rho_ij = 0.5 * (rho_i + rho_j);
    const double varphi = 0.1 * h_ij;
    const double phi_ij = h_ij * dvdr / (autopas::utils::ArrayMath::dot(dr, dr) + varphi);

    const double AV = (dvdr < 0) ? (-_alpha * c_ij * phi_ij + _beta * phi_ij * phi_ij) / rho_ij : 0;

    const std::array<double, 3> gradW_ij = SPHKernels::gradW(dr, h_ij);
    const double dv_gradW = autopas::utils::ArrayMath::dot(dv, gradW_ij);
    const double scale = i.getPressure() / (rho_i * rho_i) + j.getPressure() / (rho_j * rho_j) + AV;

    i.addDensityDot(mass_j * dv_gradW);
    i.subAcceleration(gradW_ij * (scale * mass_j));
    i.addEngDot(autopas::utils::ArrayMath::dot(gradW_ij, dv) * (scale * mass_j));

    if (newton3) {
      j.addDensityDot(mass_i * dv_gradW);
      j.addAcceleration(gradW_ij * (scale * mass_i));
      j.addEngDot(autopas::utils::ArrayMath::dot(gradW_ij, dv) * (scale * -1 * mass_i));
    }
  }
};
