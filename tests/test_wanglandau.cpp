#include "wanglandau.hpp"
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <exception>
#include <fstream>
#include <iostream>

/* std::string float128_to_string(__float128 value)
{
    char buf[128];
    quadmath_snprintf(buf, sizeof(buf), "%.4Qg", value);
    return std::string(buf);
} */

int main()
{
    try
    {
        // double J1 = -1.0;
        int L = 16;

        Config config;
        config.set<int>("lattice.system_size", L);
        config.set<std::string>("lattice.crystal_type", "rectangular");
        config.set<std::string>("lattice.boundary_conditions", "periodic");
        config.set<std::string>("lattice.interaction_type", "shell");
        config.set<double>("physical.concentration", 1.0);
        config.set<std::vector<double>>("physical.exchange_constants",
                                        {1.0});
        config.set<std::string>("simulation.initialization_type", "random");
        config.set<double>("simulation.final_ln_f", 1.0e-6);
        // config.set<double>("simulation.shake_probability", 0.01);

        algorithm::WangLandau wl(config);
        std::cout << "Start WL Simulation...\n";

        std::chrono::time_point start = std::chrono::high_resolution_clock::now();

        wl.run();

        std::chrono::time_point end = std::chrono::high_resolution_clock::now();
        long duration =
            std::chrono::duration_cast<std::chrono::seconds>(end - start)
                .count();

        double T_c = wl.find_Tc();

        std::cout << "\n=== Simulation Results ===\n";
        std::cout << "Energy states visited: " << wl.get_ln_g().size() << "\n";
        std::cout << "GS Energy: " << wl.get_E0() << "\n";
        std::cout << "Critical Temperature: " << T_c << "\n";
        std::cout << "Heat capacity at Tc: " << wl.compute_heat_capacity(T_c) << "\n";
        std::cout << "Zero T entropy: " << wl.compute_entropy(0.0) << "\n";
        std::cout << "Total time: " << duration << " seconds\n";

        std::ofstream result_file("test_wl_results.csv");
        result_file << "T,Z,E,C,U,S\n";
        result_file << std::scientific << std::setprecision(8);

        std::ostringstream buffer;
        buffer << std::scientific << std::setprecision(8);

        for (double logT = -5.0; logT <= log10(5.0); logT += 0.001)
        {
            double T = std::pow(10.0, logT);
            auto [Z, E, C, U, S] = wl.compute_all_thermodynamics(T);

            buffer << T << ","
                   << Z << ","
                   << E << ","
                   << C << ","
                   << U << ","
                   << S << "\n";
        }

        result_file << buffer.str();
        result_file.close();

        auto ln_g_ = wl.get_ln_g();
        std::vector<int64_t> keys;
        for (const auto &[key, ln_g] : ln_g_)
        {
            keys.push_back(key);
        }
        std::sort(keys.begin(), keys.end());

        std::ofstream ln_g_file("test_wl_ln_g.csv");
        ln_g_file << "key,E,ln_g,g\n";
        for (int key : keys)
        {
            double ln_g = ln_g_.at(key);
            double E = key / 10'000.0;

            ln_g_file << key << "," << std::fixed << std::setprecision(2) << E
                      << "," << std::scientific << std::setprecision(10) << ln_g
                      << "\n";
        }
        ln_g_file.close();

        system("python3 ../scripts/visualize_plots.py test_wl_results.csv");
        system("python3 ../scripts/visualize_ln_g.py");
    }
    catch (const std::exception &e)
    {
        std::cerr << "Error: " << e.what() << "\n";
        return EXIT_FAILURE;
    }

    return EXIT_SUCCESS;
}