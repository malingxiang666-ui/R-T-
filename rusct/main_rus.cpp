#include <iostream>
#include <vector>
#include <complex>
#include <gmpxx.h>
#include <string>
#include <boost/program_options.hpp>
#include <boost/timer/timer.hpp>
#include <fstream>
#include <sstream>

#if __cplusplus >= 201703L
#include <filesystem>
#else
#include <experimental/filesystem>
#endif

#include "rus/rus.h"
namespace po = boost::program_options;
namespace btm = boost::timer;
using std::cout;
using std::endl;
using std::string;
#if __cplusplus >= 201703L
namespace fs = std::filesystem;
#else
namespace fs = std::experimental::filesystem;
#endif
static void print_about_message()
{
    cout << "Copyright (c) 2013 Vadym Kliuchnikov sqct(dot)software(at)gmail(dot)com" << endl
         << endl;
    cout << "SQCT is free software: you can redistribute it and/or modify" << endl;
    cout << "it under the terms of the GNU Lesser General Public License as published by" << endl;
    cout << "the Free Software Foundation, either version 3 of the License, or" << endl;
    cout << "(at your option) any later version." << endl;
    cout << "" << endl;
    cout << "SQCT is distributed in the hope that it will be useful," << endl;
    cout << "but WITHOUT ANY WARRANTY; without even the implied warranty of" << endl;
    cout << "MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the" << endl;
    cout << "GNU Lesser General Public License for more details." << endl;
    cout << "" << endl;
    cout << "You should have received a copy of the GNU Lesser General Public License" << endl;
    cout << "along with SQCT.  If not, see <http://www.gnu.org/licenses/>." << endl;
    cout << "" << endl;
}

static mpf_class nearest_integer(const mpf_class &value)
{
    if (value >= 0)
        return floor(value + 0.5);
    return ceil(value - 0.5);
}

static std::vector<mpz_class> parse_pslq_vector(const std::string &value)
{
    std::vector<mpz_class> result;
    std::stringstream stream(value);
    std::string item;
    while (std::getline(stream, item, ','))
    {
        if (!item.empty())
            result.push_back(mpz_class(item));
    }

    if (result.size() != 4)
        throw std::runtime_error("--pslq-vector must contain exactly four comma-separated integers");

    return result;
}

int main(int ac, char *av[])
{
    set_high_precision_defaults();

    string help_topic;
    string output_file_name = "out.qasm";
    string theta_str;
    int debug_level;
    int effort;
    string epsilon_str;
    string crit;
    int iterations;
    string precision_str;
    string qubit_name;
    string ancil_name;
    string pslq_vector_str;
    int r_search_bound;
    int r_random_samples;
    double r_delta;
    int r_max_coordinate;
    int max_sde_decompose;
    int z_retry_count;
    string z_epsilon_floor_str;
    try
    {

        po::options_description desc("Allowed options");
        desc.add_options()

            ("help,H", po::value<string>(&help_topic)->implicit_value(""),
             "Produce help message, see help <option name> for more details "
             "about specific option.")

                ("theta,T", po::value<string>(&(theta_str))->default_value("pi/16"),
                 "Theta value for the unitary approximation. Example: -T pi/16")

                    ("output,O", po::value<string>(&(output_file_name))->implicit_value("out.qasm"),
                     "Output file(directory) name. Example: -O out.qasm")

                        ("debuglevel,D", po::value<int>(&debug_level)->default_value(0), "Debug level")

                            ("effort,F", po::value<int>(&effort)->default_value(0), "Effort level(>=1)")

                                ("epsilon,E", po::value<string>(&epsilon_str)->default_value("1e-10"), "Epsilon value for the unitary approximation. Example: -e 1e-10")

                                    ("criterion,C", po::value<string>(&crit)->default_value("t-count"), "Criterion for selecting the best circuit. Example: -c t-count")

                                        ("iterations,I", po::value<int>(&iterations)->implicit_value(10000), "Number of iterations in PSLQ stage. Default: 10000*effort. Example: -I 10000")

                                            ("precision,P", po::value<string>(&precision_str)->default_value("pi/128"), "Precision for the library generation. Example: -p 1e-2")

                                                ("qubit-name", po::value<string>(&qubit_name)->default_value(""), "Name of the qubit. Default: q[0]")

                                                    ("ancil-name", po::value<string>(&ancil_name)->default_value(""), "Name of the ancillary qubit. Default: a[0]")

                                                        ("database", "Produce database of gates. Based on precision and epsilon.")

                                                            ("pslq-vector", po::value<string>(&pslq_vector_str),
                                                             "Use an externally computed PSLQ vector a,b,c,d and skip internal PSLQ. Only supported for single-gate mode.")

                                                            ("r-search-bound", po::value<int>(&r_search_bound)->default_value(0),
                                                             "Search r=a+b*sqrt(2) before normalization with -bound<=a,b<=bound. Default: 0 keeps the original r=1 path.")

                                                            ("r-random-samples", po::value<int>(&r_random_samples)->default_value(0),
                                                             "Randomly sample r=a+b*sqrt(2) using the paper Stage 2 region |a +/- b*sqrt(2)| <= 2^(delta*L1/2).")

                                                            ("r-delta", po::value<double>(&r_delta)->default_value(0.1),
                                                             "Delta hyperparameter for randomized r sampling. Paper Stage 2 samples inside |a +/- b*sqrt(2)| <= 2^(delta*L1/2).")

                                                            ("r-max-coordinate", po::value<int>(&r_max_coordinate)->default_value(64),
                                                             "Engineering cap for randomized r coordinates. The sampler uses the intersection with the paper Stage 2 region. Use 0 to disable this cap.")

                                                            ("max-sde-decompose", po::value<int>(&max_sde_decompose)->default_value(80),
                                                             "Skip exact decomposition when max_sde_abs2 is above this value. Use -1 to disable the guard.")

                                                            ("z-retry-count", po::value<int>(&z_retry_count)->default_value(4),
                                                             "Retry PSLQ with tighter z precision after normalization/decomposition failure. Attempt k uses epsilon/2^(k-1).")

                                                            ("z-epsilon-floor", po::value<string>(&z_epsilon_floor_str)->default_value("1e-3"),
                                                             "Use at least this strict PSLQ z precision. Default: 1e-3 helps low target precision avoid degenerate z. Use 0 to disable it.")

                                                            ("about", "Information about the program.");

        po::variables_map vm;
        po::store(po::parse_command_line(ac, av, desc), vm);
        po::notify(vm);

        if (vm.count("about"))
        {
            print_about_message();
            return 0;
        }

        if (vm.count("database"))
        {
            if (vm.count("pslq-vector"))
            {
                std::cout << "--pslq-vector is only supported in single-gate mode" << std::endl;
                return 1;
            }
            if (!vm.count("precision") || !vm.count("epsilon"))
            {
                std::cout << "Build database requires precision and epsilon" << std::endl;
                return 1;
            }
        }

        // if (vm.count("help"))
        // {
        //     print_help(help_topic);
        //     return 0;
        // }

        RUS::CRITERION criterion;
        if (crit == "g-count")
            criterion = RUS::CRITERION::G_COUNT;
        else
            criterion = RUS::CRITERION::T_COUNT;

        if (vm.count("iterations") == 0)
            iterations = 10000 * effort;

        mpf_class epsilon;
        epsilon = RUS::parse_theta(epsilon_str);
        mpf_class z_epsilon_floor = RUS::parse_theta(z_epsilon_floor_str);
        if (!vm.count("database"))
        {
            mpf_class theta;
            theta = RUS::parse_theta(theta_str);

            if (debug_level >= 2)
                cout << "Theta: " << theta << endl;

            RUS rus(debug_level, epsilon, effort, iterations, criterion, r_search_bound,
                    r_random_samples, r_delta, r_max_coordinate, max_sde_decompose, z_retry_count,
                    z_epsilon_floor);

            circuit res;
            btm::cpu_timer timer;

            if (vm.count("pslq-vector"))
                rus.run_with_pslq_vector(theta, parse_pslq_vector(pslq_vector_str), res);
            else
                rus.run(theta, res);
            if (debug_level >= 1)
                cout << "Time: " << timer.format() << endl;
            std::ofstream ofs(output_file_name);
            QasmGenerator::to_rus_qasm(res, ofs, "", "", false);
        }
        else
        {
            string output_folder_name = output_file_name;
            fs::create_directories(output_folder_name);
            mpf_class precision;
            precision = RUS::parse_theta(precision_str);
            std::string precision_str_clean = precision_str, epsilon_str_clean = epsilon_str;

            // ? change to +-pi/4 or pi/2~0 ?
            const mpf_class pi = high_precision_pi();
            auto unit_count = mpf_class(ceil(pi / precision)).get_si(); // +-(pi-precision)
            {
                string t1, t2;
                t1 = precision_str.find("/") == string::npos ? precision_str : precision_str.replace(precision_str.find("/"), 1, "|");
                t2 = epsilon_str.find("/") == string::npos ? epsilon_str : epsilon_str.replace(epsilon_str.find("/"), 1, "|");
                output_file_name = t1 + "_" + t2;
            }

            RUS rus(debug_level, epsilon, effort, iterations, criterion, r_search_bound,
                    r_random_samples, r_delta, r_max_coordinate, max_sde_decompose, z_retry_count,
                    z_epsilon_floor);
            for (int i = -unit_count + 1; i < unit_count; i++)
            {
                mpf_class theta = i * precision;
                if (debug_level >= 2)
                    cout << "Theta: " << theta << endl;
                circuit res;
                if (debug_level >= 0)
                    cout << "RUSsyn: writing output " << (output_folder_name + "/out" + std::to_string(i) + "_" + output_file_name + ".qasm") << endl;
                std::ofstream ofs(output_folder_name + "/out" + std::to_string(i) + "_" + output_file_name + ".qasm");
                const mpf_class quarter_pi = pi / 4;
                const mpf_class quarter_pi_multiple = nearest_integer(theta / quarter_pi);
                if (abs(theta - quarter_pi * quarter_pi_multiple) < epsilon)
                {
                    if (abs(theta) < epsilon)
                        res.push_back(gateLibrary::Id);
                    else if (abs(theta) - pi / 4 < epsilon)
                        res.push_back(theta > 0 ? gateLibrary::T : gateLibrary::Td);
                    else if (abs(theta) - pi / 2 < epsilon)
                        res.push_back(theta > 0 ? gateLibrary::P : gateLibrary::Pd);
                    else if (abs(theta) - 3 * pi / 4 < epsilon)
                    {
                        res.push_back(theta > 0 ? gateLibrary::T : gateLibrary::Td);
                        res.push_back(theta > 0 ? gateLibrary::P : gateLibrary::Pd);
                    }
                    else if (abs(theta) - pi < epsilon)
                        res.push_back(gateLibrary::Z);
                    else
                        throw std::runtime_error("Unknown Status");
                    QasmGenerator::to_qasm(res, ofs, qubit_name, false);
                    continue;
                }
                else
                    rus.run(theta, res);
                QasmGenerator::to_rus_qasm(res, ofs, qubit_name, ancil_name, false);
            }
            std::ofstream config_file(output_folder_name + "/config.yaml");
            config_file << "angle_unit: " << precision_str_clean << endl;
            config_file << "epsilon: " << epsilon_str_clean << endl;
            for (int i = -unit_count + 1; i < unit_count; i++)
            {
                mpf_class theta = i * precision;
                config_file << i << ": ";

                config_file << "out" + std::to_string(i) + "_" + output_file_name + ".qasm" << endl;
            }
        }
    }
    catch (std::exception &e)
    {
        std::cerr << "Error: " << e.what() << std::endl;
        return 1;
    }
    catch (...)
    {
        std::cerr << "Exception of unknown type!" << std::endl;
        return 1;
    }
}
