#ifndef WANGLANDAU_HPP
#define WANGLANDAU_HPP

#include "calculator.hpp"
#include <unordered_map>

struct Thermodynamics
{
  double Z, E, C, U, S;
};

namespace algorithm
{

  class WangLandau
  {
  public:
    explicit WangLandau(const Config &config);

    void run();

    double compute_ln_partition_function(double T) const;
    double compute_partition_function(double T) const;
    double compute_average_energy(double T) const;
    double compute_free_energy(double T) const;
    double compute_entropy(double T) const;
    double compute_heat_capacity(double T) const;
    double compute_energy_cumulant(double T) const;

    Thermodynamics compute_all_thermodynamics(double T) const;

    double find_Tc() const;

    auto get_ln_g() const
    {
      std::unordered_map<int, double> ln_g_norm = ln_g_;
      for (auto &[key, ln_g] : ln_g_norm)
        ln_g -= g0_;

      return ln_g_norm;
    }

    double get_E0() const { return E0_; }
    double get_g0() const { return g0_; }

  private:
    Random rng_;

    lattice::Atoms atoms_;
    const physics::Calculator calc_;

    const double final_ln_f_;
    const double shake_probability_;

    std::unordered_map<int, double> ln_g_;
    std::unordered_map<int, uint64_t> histogram_;

    double ln_f_ = 1.0;
    double current_energy_;

    double E0_;
    double g0_;

    void sweep();
    void step();

    bool try_flip(int old_key, int new_key, double new_energy);

    int sweeps_since_check_ = 0;
    void check_flatness();
  };

} // namespace algorithm

#endif // WANGLANDAU_HPP
