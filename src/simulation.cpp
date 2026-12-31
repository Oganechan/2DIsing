#include "simulation.hpp"
#include "wanglandau.hpp"
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <omp.h>
#include <ostream>
#include <sstream>
#include <string>
#include <vector>
#include <chrono>

namespace
{
    template <typename T>
    T compute_average(const std::vector<T> &values)
    {
        T sum = std::accumulate(values.begin(), values.end(), 0.0);
        return sum / values.size();
    }

    double compute_stddev(const std::vector<double> &values)
    {
        double mean = compute_average(values);

        double sum_sq = 0.0;
        for (double v : values)
            sum_sq += (v - mean) * (v - mean);

        return std::sqrt(sum_sq / (values.size() - 1));
    }

    double extrapolate_Tc(const std::vector<double> &inv_L,
                          const std::vector<double> &Tc)
    {
        if (inv_L.size() < 2)
            return Tc[0];

        double sum_x = 0.0, sum_y = 0.0, sum_xy = 0.0, sum_x2 = 0.0;
        int n = inv_L.size();

        for (int i = 0; i < n; ++i)
        {
            sum_x += inv_L[i];
            sum_y += Tc[i];
            sum_xy += inv_L[i] * Tc[i];
            sum_x2 += inv_L[i] * inv_L[i];
        }

        double slope = (n * sum_xy - sum_x * sum_y) / (n * sum_x2 - sum_x * sum_x);
        double intercept = (sum_y - slope * sum_x) / n;

        return intercept;
    }
} // namespace

Simulation::Simulation(Config &base_cfg)
    : base_cfg_(base_cfg),
      concentration_(base_cfg.get<double>("physical.concentration")),
      final_ln_f_(base_cfg.get<double>("simulation.final_ln_f")),
      n_realizations_(base_cfg.get<int>("simulation.number_realizations")),
      lattice_sizes_(
          base_cfg.get<std::vector<int>>("simulation.lattice_sizes")),
      r_values_(base_cfg.get<std::vector<double>>("simulation.r_values")) {}

void Simulation::run()
{
    const int num_steps = 1'000;
    const double min_logT = -3.0;
    const double max_logT = std::log10(5.0);

    std::string sim_name = generate_simulation_name();
    output_dir_ = fs::path("results") / sim_name;
    fs::create_directories(output_dir_.string());

    config_backup();

    std::cout << "Results will be saved to: " << output_dir_ << "\n\n";

    for (double r : r_values_)
    {
        std::cout << "Progressing r = " << r << "\n";

        fs::path r_path = output_dir_ / ("r" + std::to_string(r).substr(0, 5));
        fs::create_directories(r_path);

        std::chrono::time_point start = std::chrono::steady_clock::now();

        for (int L : lattice_sizes_)
        {
            std::vector<double> Tc_realize(n_realizations_);
            std::vector<std::vector<double>> E_realize(
                num_steps, std::vector<double>(n_realizations_));
            std::vector<std::vector<double>> C_realize(
                num_steps, std::vector<double>(n_realizations_));
            std::vector<std::vector<double>> U_realize(
                num_steps, std::vector<double>(n_realizations_));
            std::vector<std::vector<double>> S_realize(
                num_steps, std::vector<double>(n_realizations_));

#pragma omp parallel for schedule(dynamic) proc_bind(close)
            for (int rep = 0; rep < n_realizations_; ++rep)
            {
                Config config = base_cfg_;
                config.set<int>("lattice.system_size", L);

                if (config.get<std::string>("lattice.crystal_type") == "rectangular")
                {
                    config.set<std::vector<double>>("physical.exchange_constants",
                                                    {-1.0, -r});
                }
                else if (config.get<std::string>("lattice.crystal_type") == "rectangular_anisotropic")
                {
                    config.set<std::vector<double>>("physical.exchange_constants",
                                                    {-1.0, -config.get<double>("physical.concentration"), -r});
                }
                else
                {
                    config.set<std::vector<double>>("physical.exchange_constants",
                                                    {r, -1.0, -1.0});
                }

                algorithm::WangLandau wl(config);
                wl.run();

                for (int i = 0; i < num_steps; ++i)
                {
                    double logT = min_logT + (max_logT - min_logT) * i / (num_steps - 1);
                    double T = std::pow(10.0, logT);

                    auto [Z, E, C, U, S] = wl.compute_all_thermodynamics(T);

                    E_realize[i][rep] = E;
                    C_realize[i][rep] = C;
                    U_realize[i][rep] = U;
                    S_realize[i][rep] = S;
                }

                double Tc = wl.find_Tc();
                Tc_realize[rep] = Tc;
            }

            std::chrono::time_point end = std::chrono::steady_clock::now();
            long duration = std::chrono::duration_cast<std::chrono::seconds>(end - start).count();

            std::cout << " L = " << L << ", t = " << duration << " seconds" << std::endl;

            std::ofstream f(r_path / ("L" + std::to_string(L) + "results.csv"));
            f << "T,E,C,U,S\n";
            for (int i = 0; i < num_steps; ++i)
            {
                double logT = min_logT + (max_logT - min_logT) * i / (num_steps - 1);
                double T = std::pow(10.0, logT);

                double average_E = compute_average(E_realize[i]);
                double average_C = compute_average(C_realize[i]);
                double average_U = compute_average(U_realize[i]);
                double average_S = compute_average(S_realize[i]);

                f << T << ",";
                f << average_E << ",";
                f << average_C << ",";
                f << average_U << ",";
                f << average_S << "\n";
            }
            f.close();

            all_Tc_[r][L] = compute_average(Tc_realize);
        }
    }
}

void Simulation::save_results() const
{
    std::ofstream raw(output_dir_ / "raw_results.csv");
    raw << "L,r,Tc\n";
    for (int L : lattice_sizes_)
    {
        for (double r : r_values_)
        {
            raw << L << "," << r << "," << all_Tc_.at(r).at(L) << "\n";
        }
    }
    raw.close();

    std::ofstream results(output_dir_ / "results.csv");
    results << "c,r,Tc\n";
    for (double r : r_values_)
    {
        std::vector<double> inv_L;
        std::vector<double> Tc_means;

        for (int L : lattice_sizes_)
        {
            auto &Tc_mean = all_Tc_.at(r).at(L);
            inv_L.push_back(1.0 / L);
            Tc_means.push_back(Tc_mean);
        }

        double Tc_extrap = extrapolate_Tc(inv_L, Tc_means);
        results << concentration_ << "," << r << "," << Tc_extrap << "\n";
    }
    results.close();
}

std::string Simulation::generate_simulation_name() const
{
    std::ostringstream name;
    name << base_cfg_.get<std::string>("lattice.crystal_type") << "_";
    name << "c" << std::fixed << std::setprecision(2) << concentration_ << "_";
    name << "R" << n_realizations_ << "_";
    name << "f" << std::scientific << std::setprecision(2) << final_ln_f_ << "_";

    auto now = std::chrono::system_clock::now();
    std::time_t t = std::chrono::system_clock::to_time_t(now);
    std::tm *timeinfo = std::localtime(&t);
    std::ostringstream timestamp;
    timestamp << std::put_time(timeinfo, "%Y%m%d_%H%M%S");

    name << timestamp.str();

    return name.str();
}

void Simulation::config_backup()
{
    fs::path config_file_path = output_dir_ / "config_backup.json";
    std::ofstream config_file(config_file_path);
    config_file << base_cfg_.get().dump(4);
    config_file.close();
}