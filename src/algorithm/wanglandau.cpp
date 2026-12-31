#include "wanglandau.hpp"
#include <cmath>
#include <limits>
#include <vector>
#include <unordered_set>

namespace
{

    int energy_to_key(double energy)
    {
        return static_cast<int>(std::round(energy * 10'000.0));
    }

    double key_to_energy(int key) { return key / 10'000.0; }

    double log_sum_exp(const std::vector<double> &w)
    {
        if (w.empty())
            return -std::numeric_limits<double>::infinity();

        double max_w = *std::max_element(w.begin(), w.end());
        double sum = 0.0;

        for (double val : w)
            sum += std::exp(val - max_w);

        return max_w + std::log(sum);
    }

} // namespace

algorithm::WangLandau::WangLandau(const Config &config)
    : atoms_(config, rng_), calc_(atoms_, config),
      final_ln_f_(config.get<double>("simulation.final_ln_f")),
      shake_probability_(config.get<double>("simulation.shake_probability")) {}

void algorithm::WangLandau::run()
{
    ln_f_ = 1.0;
    ln_g_.clear();
    histogram_.clear();

    current_energy_ = calc_.calculate_total_energy();

    while (ln_f_ > final_ln_f_)
        sweep();

    int min_key = std::numeric_limits<int>::max();
    for (const auto &[key, ln_g] : ln_g_)
    {
        if (key < min_key)
            min_key = key;
    }
    E0_ = key_to_energy(min_key);

    std::vector<double> all_ln_g;
    for (const auto &[key, ln_g] : ln_g_)
        all_ln_g.push_back(ln_g);

    double ln_Z_raw = log_sum_exp(all_ln_g);
    double ln_Z_target = atoms_.get_magnetic_count() * std::log(2.0);
    g0_ = ln_Z_raw - ln_Z_target;
}

void algorithm::WangLandau::sweep()
{
    int step_count = atoms_.get_magnetic_count();
    while (step_count-- > 0)
        step();

    if (sweeps_since_check_++ >= 1'000)
    {
        sweeps_since_check_ = 0;
        check_flatness();
    }
}

void algorithm::WangLandau::step()
{
    const auto &magnetic_atoms = atoms_.get_magnetic_atoms();

    /* if (rng_.bernoulli(shake_probability_))
    {
        const int magnetic_count = atoms_.get_magnetic_count();

        double shake_fraction = 0.3 + 0.4 * rng_.uniform_real(0.0, 1.0);
        int num_to_flip = static_cast<int>(shake_fraction * magnetic_count);

        std::vector<int> shuffled = magnetic_atoms;
        std::shuffle(shuffled.begin(), shuffled.end(), rng_.engine());

        for (int i = 0; i < num_to_flip; ++i)
            atoms_.flip_spin(shuffled[i]);

        double old_E = current_energy_;
        double new_E = calc_.calculate_total_energy();

        int old_key = energy_to_key(old_E);
        int new_key = energy_to_key(new_E);

        if (!try_flip(old_key, new_key, new_E))
            for (int i = 0; i < num_to_flip; ++i)
                atoms_.flip_spin(shuffled[i]);

        return;
    } */

    int random_atom_id =
        magnetic_atoms[rng_.uniform_int<int>(0, magnetic_atoms.size() - 1)];

    double old_E = current_energy_;
    double dE = calc_.calculate_flip_energy(random_atom_id);
    double new_E = old_E + dE;

    int old_key = energy_to_key(old_E);
    int new_key = energy_to_key(new_E);

    if (try_flip(old_key, new_key, new_E))
        atoms_.flip_spin(random_atom_id);
}

bool algorithm::WangLandau::try_flip(int old_key, int new_key,
                                     double new_energy)
{
    auto [it_ln_old, _] = ln_g_.try_emplace(old_key, 0.0);
    auto [it_ln_new, __] = ln_g_.try_emplace(new_key, 0.0);
    auto [it_hist_old, ___] = histogram_.try_emplace(old_key, 0);
    auto [it_hist_new, ____] = histogram_.try_emplace(new_key, 0);

    double acceptance =
        std::min(1.0, std::exp(it_ln_old->second - it_ln_new->second));
    bool accepted = rng_.bernoulli(acceptance);

    if (accepted)
    {
        current_energy_ = new_energy;
        it_ln_new->second += ln_f_;
        it_hist_new->second++;
    }
    else
    {
        it_ln_old->second += ln_f_;
        it_hist_old->second++;
    }

    return accepted;
}

void algorithm::WangLandau::check_flatness()
{
    if (histogram_.size() == 0)
        return;

    int total = 0;
    int min_h = std::numeric_limits<int>::max();

    for (const auto &[energy, count] : histogram_)
    {
        total += count;
        if (count < min_h)
            min_h = count;
    }

    double avg = static_cast<double>(total) / histogram_.size();
    bool is_flat = (min_h > 0.8 * avg);

    if (is_flat)
    {
        ln_f_ *= 0.5;
        histogram_.clear();
    }
}

double algorithm::WangLandau::compute_ln_partition_function(double T) const
{
    std::vector<double> weights;
    for (const auto &[key, ln_g] : ln_g_)
    {
        double E = key_to_energy(key);
        double w = ln_g - g0_ - (E - E0_) / T;

        weights.push_back(w);
    }

    double ln_sum = log_sum_exp(weights);
    return -E0_ / T + ln_sum;
}

double algorithm::WangLandau::compute_partition_function(double T) const
{
    return std::exp(compute_ln_partition_function(T));
}

double algorithm::WangLandau::compute_average_energy(double T) const
{
    std::vector<double> weights;
    double max_w = -std::numeric_limits<double>::infinity();

    for (const auto &[key, ln_g] : ln_g_)
    {
        double E = key_to_energy(key);
        double w = ln_g - g0_ - (E - E0_) / T;

        weights.push_back(w);
        if (w > max_w)
            max_w = w;
    }

    double sum_exp = 0.0, sum_E = 0.0;
    size_t idx = 0;

    for (const auto &[key, ln_g] : ln_g_)
    {
        double rel = std::exp(weights[idx++] - max_w);
        double E = key_to_energy(key);

        sum_exp += rel;
        sum_E += E * rel;
    }

    return sum_E / sum_exp;
}

double algorithm::WangLandau::compute_free_energy(double T) const
{
    std::vector<double> weights;
    double max_w = -std::numeric_limits<double>::infinity();

    for (const auto &[key, ln_g] : ln_g_)
    {
        double E = key_to_energy(key);
        double w = ln_g - g0_ - (E - E0_) / T;

        weights.push_back(w);
        if (w > max_w)
            max_w = w;
    }

    double sum_exp = 0.0;

    for (double w : weights)
        sum_exp += std::exp(w - max_w);

    double lnZ = -E0_ / T + max_w + std::log(sum_exp);
    return -T * lnZ;
}

double algorithm::WangLandau::compute_entropy(double T) const
{
    const int N = atoms_.get_magnetic_count();

    if (T < 1.0e-10)
    {
        double S0 = (ln_g_.at(energy_to_key(E0_)) - g0_) / N;
        return S0;
    }

    double U = compute_average_energy(T);
    double F = compute_free_energy(T);

    double S = (U - F) / T;
    return S / N;
}

double algorithm::WangLandau::compute_heat_capacity(double T) const
{
    const int N = atoms_.get_magnetic_count();

    std::vector<double> weights;
    double max_w = -std::numeric_limits<double>::infinity();

    for (const auto &[key, ln_g] : ln_g_)
    {
        double E = key_to_energy(key);
        double w = ln_g - g0_ - (E - E0_) / T;

        weights.push_back(w);
        if (w > max_w)
            max_w = w;
    }

    double sum_exp = 0.0, sum_E = 0.0, sum_E2 = 0.0;
    size_t idx = 0;

    for (const auto &[key, ln_g] : ln_g_)
    {
        double rel = std::exp(weights[idx++] - max_w);
        double E = key_to_energy(key);

        sum_exp += rel;
        sum_E += E * rel;
        sum_E2 += E * E * rel;
    }

    double U = sum_E / sum_exp;
    double U2 = sum_E2 / sum_exp;

    double C = (U2 - U * U) / (T * T);
    return C / N;
}

double algorithm::WangLandau::compute_energy_cumulant(double T) const
{
    const int N = atoms_.get_magnetic_count();

    std::vector<double> weights;
    double max_w = -std::numeric_limits<double>::infinity();

    for (const auto &[key, ln_g] : ln_g_)
    {
        double E = key_to_energy(key);
        double w = ln_g - g0_ - (E - E0_) / T;

        weights.push_back(w);
        if (w > max_w)
            max_w = w;
    }

    double sum_exp = 0.0, sum_E2 = 0.0, sum_E4 = 0.0;
    size_t idx = 0;

    for (const auto &[key, ln_g] : ln_g_)
    {
        double rel = std::exp(weights[idx++] - max_w);
        double E = key_to_energy(key);

        sum_exp += rel;
        sum_E2 += E * E * rel;
        sum_E4 += E * E * E * E * rel;
    }

    double U2 = sum_E2 / sum_exp;
    double U4 = sum_E4 / sum_exp;

    return 1.0 - U4 / (3.0 * U2 * U2);
}

Thermodynamics algorithm::WangLandau::compute_all_thermodynamics(double T) const
{
    const int N = atoms_.get_magnetic_count();

    std::vector<double> weights;
    double max_w = -std::numeric_limits<double>::infinity();

    for (const auto &[key, ln_g] : ln_g_)
    {
        double E = key_to_energy(key);
        double w = ln_g - g0_ - (E - E0_) / T;

        weights.push_back(w);
        if (w > max_w)
            max_w = w;
    }

    double sum_exp = 0.0, sum_E = 0.0, sum_E2 = 0.0, sum_E4 = 0.0;
    size_t idx = 0;

    for (const auto &[key, ln_g] : ln_g_)
    {
        double rel = std::exp(weights[idx++] - max_w);
        double E = key_to_energy(key);
        double E2 = E * E;

        sum_exp += rel;
        sum_E += E * rel;
        sum_E2 += E2 * rel;
        sum_E4 += E2 * E2 * rel;
    }

    double U = sum_E / sum_exp;
    double U2 = sum_E2 / sum_exp;
    double U4 = sum_E4 / sum_exp;

    double lnZ = -E0_ / T + max_w + std::log(sum_exp);

    Thermodynamics results;
    results.Z = std::exp(lnZ);
    results.E = U;
    results.C = (U2 - U * U) / (T * T * N);
    results.U = 1.0 - U4 / (3.0 * U2 * U2);
    results.S = (U + T * lnZ) / (T * N);

    return results;
}

double algorithm::WangLandau::find_Tc() const
{
    double Tc = 0.0;
    double max_C = -1.0;

    for (double logT = -5.0; logT <= 1.0; logT += 0.001)
    {
        double T = std::pow(10.0, logT);
        double C = compute_heat_capacity(T);

        if (C < 1.0e-3)
            continue;

        if (C > max_C)
        {
            max_C = C;
            Tc = T;
        }
        else if (C < max_C * 0.8)
            return Tc;
    }

    return Tc;
}