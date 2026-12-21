
/**
 * @file SPHParticle.h
 * Defines the particle representation used by the AutoSPH simulator.
 */

#pragma once

#include <cstring>
#include <vector>

#include "autopas/particles/ParticleDefinitions.h"
#include "autopas/utils/ArrayMath.h"

/**
 * Basic SPHParticle class storing physical state and SoA accessors for AutoPas.
 *
 * Extends `autopas::ParticleBaseFP64` with SPH-specific fields such as density, pressure, smoothing length, speed of
 * sound, acceleration, energy, and boundary/ghost markers.
 */
class SPHParticle : public autopas::ParticleBaseFP64 {
 public:
  /**
   * Default constructor of SPHParticle.
   * Will initialize all values to some basic defaults.
   */
  SPHParticle()
      : autopas::ParticleBaseFP64(),
        _density(0.),
        _density_dot(0.),
        _pressure(0.),
        _mass(0.),
        _smth(0.),
        _snds(0.),
        _acc{0., 0., 0.},
        _energy_dot(0.),
        _energy(0.),
        _dt(0.),
        _vel_half{0., 0., 0.},
        _eng_half(0.) {}

  /**
   * Constructor of the SPHParticle class.
   * @param r Position of the particle.
   * @param v Velocity of the particle.
   * @param id Unique identifier of the particle.
   * @param mass Mass of the particle.
   * @param smth Smoothing length of the particle.
   * @param snds Speed of sound.
   */
  SPHParticle(const std::array<double, 3> &r, const std::array<double, 3> &v, unsigned long id, double mass,
              double smth, double snds)
      : autopas::ParticleBaseFP64(r, v, id),
        _density(0.),
        _density_dot(0.),
        _pressure(0.),
        _mass(mass),
        _smth(smth),
        _snds(snds),
        _acc{0., 0., 0.},
        _energy_dot(0.),
        _energy(0.),
        _dt(0.),
        _vel_half{0., 0., 0.},
        _eng_half(0.) {}

  /**
   * Destructor of the SPHParticle.
   */
  ~SPHParticle() override = default;

  /**
   * Attribute names for the SoA arrays used by AutoPas.
   */
  enum AttributeNames : int {
    ptr,
    mass,
    posX,
    posY,
    posZ,
    smth,
    density,
    densityDot,
    velX,
    velY,
    velZ,
    soundSpeed,
    pressure,
    accX,
    accY,
    accZ,
    engDot,
    ownershipState
  };

  /**
   * Gets the particle mass.
   * @return Mass of the particle.
   */
  double getMass() const { return _mass; }

  /**
   * Gets the particle smoothing length.
   * @return Smoothing length of the particle.
   */
  double getSmoothingLength() const { return _smth; }

  /**
   * Gets the particle density.
   * @return Current density of the particle.
   */
  double getDensity() const { return _density; }

  /**
   * Gets the time derivative of the particle density.
   * @return Rate of change of density.
   */
  double getDensityDot() const { return _density_dot; }

  /**
   * Gets the particle speed of sound.
   * @return Speed of sound.
   */
  double getSoundSpeed() const { return _snds; }

  /**
   * Gets the particle pressure.
   * @return Current pressure of the particle.
   */
  double getPressure() const { return _pressure; }

  /**
   * Gets the particle acceleration vector.
   * @return Const reference to the 3D acceleration vector.
   */
  const std::array<double, 3> &getAcceleration() const { return _acc; }

  /**
   * Gets the half-step velocity used by leapfrog/predictor-corrector integrators.
   * @return Const reference to the 3D half-step velocity vector.
   */
  const std::array<double, 3> &getVel_half() const { return _vel_half; }

  /**
   * Gets the time derivative of the particle internal energy.
   * @return Rate of change of energy.
   */
  double getEngDot() const { return _energy_dot; }

  /**
   * Checks whether this particle is a static boundary particle.
   * @return True if the particle represents a domain boundary.
   */
  bool isBoundary() const { return _isBoundary; }

  /**
   * Marks whether this particle is a static boundary particle.
   * @param isBoundary True to mark the particle as a boundary particle.
   */
  void setIsBoundary(bool isBoundary) { _isBoundary = isBoundary; }

  /**
   * Checks whether this particle is a mirrored ghost particle.
   * @return True if the particle is a ghost particle.
   */
  bool isGhost() const { return _isGhost; }

  /**
   * Marks whether this particle is a mirrored ghost particle.
   * @param isGhost True to mark the particle as a ghost particle.
   */
  void setIsGhost(bool isGhost) { _isGhost = isGhost; }

  /**
   * Sets the particle acceleration vector.
   * @param acc New 3D acceleration vector.
   */
  void setAcceleration(const std::array<double, 3> &acc) { _acc = acc; }

  /**
   * Sets the particle density.
   * @param density New density value.
   */
  void setDensity(double density) { _density = density; }

  /**
   * Sets the time derivative of the particle density.
   * @param density_dot New rate of change of density.
   */
  void setDensityDot(double density_dot) { _density_dot = density_dot; }

  /**
   * Sets the particle pressure.
   * @param pressure New pressure value.
   */
  void setPressure(double pressure) { _pressure = pressure; }

  /**
   * Sets the particle internal energy.
   * @param energy New energy value.
   */
  void setEnergy(double energy) { _energy = energy; }

  /**
   * Sets the half-step velocity vector.
   * @param vel_half New 3D half-step velocity vector.
   */
  void setVel_half(const std::array<double, 3> &vel_half) { SPHParticle::_vel_half = vel_half; }

  /**
   * Sets the time derivative of the particle internal energy.
   * @param eng_dot New rate of change of energy.
   */
  void setEngDot(double eng_dot) { _energy_dot = eng_dot; }

  /**
   * Adds a delta to the particle density.
   * @param density Density increment.
   */
  void addDensity(double density) { _density += density; }

  /**
   * Accumulates a contribution to the time derivative of the density.
   * @param density_dot Density-rate contribution.
   */
  void addDensityDot(double density_dot) { _density_dot += density_dot; }

  /**
   * Adds a vector to the particle acceleration.
   * @param acc Acceleration increment.
   */
  void addAcceleration(const std::array<double, 3> &acc) {
    using namespace autopas::utils::ArrayMath::literals;
    _acc += acc;
  }

  /**
   * Subtracts a vector from the particle acceleration.
   * @param acc Acceleration decrement.
   */
  void subAcceleration(const std::array<double, 3> &acc) {
    using namespace autopas::utils::ArrayMath::literals;
    _acc -= acc;
  }

  /**
   * Adds a delta to the particle internal energy.
   * @param energy Energy increment.
   */
  void addEnergy(double energy) { _energy += energy; }

  /**
   * Accumulates a contribution to the time derivative of the internal energy.
   * @param eng_dot Energy-rate contribution.
   */
  void addEngDot(double eng_dot) { _energy_dot += eng_dot; }

  /**
   * Computes and stores the particle pressure using a clamped linear equation of state.
   *
   * Evaluates \f$p = \max\left(0, c_s^2 (\rho - \rho_0)\right)\f$ if the current density is positive; otherwise leaves
   * `_pressure` unchanged.
   * @param density_0 Reference rest density \f$\rho_0\f$.
   */
  void calcPressure(double density_0) {
    if (_density <= 0.0) return;
    _pressure = std::max(0.0, _snds * _snds * (_density - density_0));
  }

  /**
   * SoA arrays type corresponding to AttributeNames.
   */
  using SoAArraysType = autopas::utils::SoAType<SPHParticle *,
                                                double,  // mass
                                                double,  // posX
                                                double,  // posY
                                                double,  // posZ
                                                double,  // smth
                                                double,  // density
                                                double,  // densityDot
                                                double,  // velX
                                                double,  // velY
                                                double,  // velZ
                                                double,  // soundSpeed
                                                double,  // pressure
                                                double,  // accX
                                                double,  // accY
                                                double,  // accZ
                                                double,  // engDot
                                                autopas::OwnershipState>::Type;

  /**
   * Non-const getter for the pointer of this object.
   * @tparam attribute Attribute name.
   * @return this.
   */
  template <AttributeNames attribute, std::enable_if_t<attribute == AttributeNames::ptr, bool> = true>
  constexpr typename std::tuple_element<attribute, SoAArraysType>::type::value_type get() {
    return this;
  }

  /**
   * Getter, which allows access to an attribute using the corresponding attribute name (defined in AttributeNames).
   * @tparam attribute Attribute name.
   * @return Value of the requested attribute.
   */
  template <AttributeNames attribute, std::enable_if_t<attribute != AttributeNames::ptr, bool> = true>
  constexpr typename std::tuple_element<attribute, SoAArraysType>::type::value_type get() const {
    if constexpr (attribute == AttributeNames::mass) {
      return getMass();
    } else if constexpr (attribute == AttributeNames::posX) {
      return getR()[0];
    } else if constexpr (attribute == AttributeNames::posY) {
      return getR()[1];
    } else if constexpr (attribute == AttributeNames::posZ) {
      return getR()[2];
    } else if constexpr (attribute == AttributeNames::smth) {
      return getSmoothingLength();
    } else if constexpr (attribute == AttributeNames::density) {
      return getDensity();
    } else if constexpr (attribute == AttributeNames::densityDot) {
      return getDensityDot();
    } else if constexpr (attribute == AttributeNames::velX) {
      return getV()[0];
    } else if constexpr (attribute == AttributeNames::velY) {
      return getV()[1];
    } else if constexpr (attribute == AttributeNames::velZ) {
      return getV()[2];
    } else if constexpr (attribute == AttributeNames::soundSpeed) {
      return getSoundSpeed();
    } else if constexpr (attribute == AttributeNames::pressure) {
      return getPressure();
    } else if constexpr (attribute == AttributeNames::accX) {
      return getAcceleration()[0];
    } else if constexpr (attribute == AttributeNames::accY) {
      return getAcceleration()[1];
    } else if constexpr (attribute == AttributeNames::accZ) {
      return getAcceleration()[2];
    } else if constexpr (attribute == AttributeNames::engDot) {
      return getEngDot();
    } else if constexpr (attribute == AttributeNames::ownershipState) {
      return this->_ownershipState;
    } else {
      autopas::utils::ExceptionHandler::exception("SPHParticle::get: unknown attribute");
    }
  }

  /**
   * Setter, which allows setting an attribute using the corresponding attribute name (defined in AttributeNames).
   * @note The branches for `mass`, `smth`, and `soundSpeed` call `setMass`, `setSmoothingLength`, and `setSoundSpeed`,
   * which are currently not declared on `SPHParticle`. These branches are unused because only AoS data layout is
   * enabled in `main.cpp`.
   * @tparam attribute Attribute name.
   * @param value New value of the requested attribute.
   */
  template <AttributeNames attribute>
  constexpr void set(typename std::tuple_element<attribute, SoAArraysType>::type::value_type value) {
    if constexpr (attribute == AttributeNames::mass) {
      setMass(value);
    } else if constexpr (attribute == AttributeNames::posX) {
      _r[0] = value;
    } else if constexpr (attribute == AttributeNames::posY) {
      _r[1] = value;
    } else if constexpr (attribute == AttributeNames::posZ) {
      _r[2] = value;
    } else if constexpr (attribute == AttributeNames::smth) {
      setSmoothingLength(value);
    } else if constexpr (attribute == AttributeNames::density) {
      setDensity(value);
    } else if constexpr (attribute == AttributeNames::densityDot) {
      setDensityDot(value);
    } else if constexpr (attribute == AttributeNames::velX) {
      _v[0] = value;
    } else if constexpr (attribute == AttributeNames::velY) {
      _v[1] = value;
    } else if constexpr (attribute == AttributeNames::velZ) {
      _v[2] = value;
    } else if constexpr (attribute == AttributeNames::soundSpeed) {
      setSoundSpeed(value);
    } else if constexpr (attribute == AttributeNames::pressure) {
      setPressure(value);
    } else if constexpr (attribute == AttributeNames::accX) {
      _acc[0] = value;
    } else if constexpr (attribute == AttributeNames::accY) {
      _acc[1] = value;
    } else if constexpr (attribute == AttributeNames::accZ) {
      _acc[2] = value;
    } else if constexpr (attribute == AttributeNames::engDot) {
      setEngDot(value);
    } else if constexpr (attribute == AttributeNames::ownershipState) {
      _ownershipState = value;
    } else {
      autopas::utils::ExceptionHandler::exception("SPHParticle::set: unknown attribute");
    }
  }

 private:
  /**
   * Particle density.
   */
  double _density;
  /**
   * Time derivative of the particle density.
   */
  double _density_dot;
  /**
   * Particle pressure.
   */
  double _pressure;
  /**
   * Particle mass.
   */
  double _mass;
  /**
   * Kernel smoothing length.
   */
  double _smth;
  /**
   * Speed of sound used in the equation of state and artificial viscosity.
   */
  double _snds;

  /**
   * Current acceleration vector.
   */
  std::array<double, 3> _acc;
  /**
   * Time derivative of the particle internal energy.
   */
  double _energy_dot;
  /**
   * Particle internal energy.
   */
  double _energy;
  /**
   * Local time step allowed by this particle (currently unused).
   */
  double _dt;

  /**
   * Velocity at half time step (currently unused by the active Velocity Verlet integration).
   */
  std::array<double, 3> _vel_half;
  /**
   * Energy at half time step (currently unused).
   */
  double _eng_half;

  /**
   * Flag indicating whether this particle represents a static domain boundary.
   */
  bool _isBoundary = false;
  /**
   * Flag indicating whether this particle is a mirrored ghost halo particle.
   */
  bool _isGhost = false;
};
