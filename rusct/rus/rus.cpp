#include "rus.h"
#include "output.h"
#include <limits>
#include <random>
#include <set>
#include <cmath>

namespace
{
real_t to_real(const int_t &value)
{
    return real_t(value.get_str(), HIGH_PRECISION_BITS);
}

complex_t omega_ring_to_complex(const Normalization::OmegaRing &z)
{
    const real_t sqrt2_over_2 = SQRT2 / 2;
    const real_t real_part = to_real(z[0]) + sqrt2_over_2 * (to_real(z[1]) - to_real(z[3]));
    const real_t imag_part = to_real(z[2]) + sqrt2_over_2 * (to_real(z[1]) + to_real(z[3]));
    return complex_t(real_part, imag_part);
}

std::vector<std::complex<mpf_class>> to_pslq_result(const std::vector<mpz_class> &values)
{
    if (values.size() != 4)
        throw std::runtime_error("PSLQ vector must contain exactly four integers");

    std::vector<std::complex<mpf_class>> result;
    for (const auto &value : values)
        result.push_back(std::complex<mpf_class>(mpf_class(value), 0));
    return result;
}

}

RUS::RUS(int debug_level, const mpf_class &epsilon, int effort_level, CRITERION criterion)
    : RUS(debug_level, epsilon, effort_level, 10000 * effort_level, criterion) {}
RUS::RUS(int debug_level, const mpf_class &epsilon, int effort_level, int pslq_iters, CRITERION criterion)
    : RUS(debug_level, epsilon, effort_level, pslq_iters, criterion, 0, 0, 0.1, 64, 80, 4, 0) {}
RUS::RUS(int debug_level, const mpf_class &epsilon, int effort_level, int pslq_iters, CRITERION criterion,
         int r_search_bound_value, int r_random_samples_value, double r_delta_value, int r_max_coordinate_value,
         int max_sde_for_decompose_value, int z_retry_count_value, const mpf_class &z_epsilon_floor_value)
    : idb(debug_level),
      eps(epsilon), effort(effort_level), pslq_max_iter(pslq_iters),
      r_search_bound(r_search_bound_value), r_random_samples(r_random_samples_value), r_delta(r_delta_value),
      r_max_coordinate(r_max_coordinate_value), max_sde_for_decompose(max_sde_for_decompose_value),
      z_retry_count(z_retry_count_value), z_epsilon_floor(z_epsilon_floor_value),
      crit(criterion) {}

void RUS::run(const mpf_class &theta, circuit &best_cir)
{
    std::string last_error = "no PSLQ result";
    mpf_class initial_design_eps = eps;
    if (z_epsilon_floor > 0 && z_epsilon_floor < initial_design_eps)
        initial_design_eps = z_epsilon_floor;
    mpf_class design_eps = initial_design_eps * 2;
    const int retries = std::max(1, z_retry_count);

    for (int attempt = 1; attempt <= retries; ++attempt)
    {
        design_eps /= 2;
        if (idb >= 1)
        {
            std::cout << "Stage 1: PSLQ";
            if (retries > 1)
                std::cout << " attempt " << attempt << "/" << retries
                          << ", z epsilon = " << design_eps;
            std::cout << "\n";
        }

        std::vector<std::complex<mpf_class>> x = create_vector(theta);
        auto get_error = gen_error_function(theta);
        PslqComplex pslq(x, design_eps, pslq_max_iter, idb, effort, get_error);
        pslq.run();
        auto results = pslq.get_results();

        if (results.empty())
        {
            last_error = "PSLQ produced no candidate z";
            continue;
        }

        int r_count = 0;
        for (auto r : results)
        {
            try
            {
                process_pslq_result(theta, r, ++r_count, best_cir);
                return;
            }
            catch (std::exception &e)
            {
                last_error = e.what();
                if (idb >= 1)
                    std::cout << "Candidate z failed at epsilon " << design_eps
                              << ": " << e.what() << std::endl;
            }
        }
    }

    throw std::runtime_error("Failed to synthesize after z precision retries: " + last_error);
}

void RUS::run_with_pslq_vector(const mpf_class &theta, const std::vector<mpz_class> &pslq_vector, circuit &best_cir)
{
    std::vector<std::complex<mpf_class>> r = to_pslq_result(pslq_vector);
    process_pslq_result(theta, r, 1, best_cir);
}

void RUS::process_pslq_result(const mpf_class &theta, const std::vector<std::complex<mpf_class>> &r, int r_count, circuit &best_cir)
{
    Normalization::OmegaRing z = create_omega_ring(r);
    auto cz = omega_ring_to_complex(z);
    real_t error = abs(2 * ((decltype(cz)(cos(theta / 2), sin(theta / 2))) * cz).imag() / abs(cz));

    if (error >= eps)
        throw std::runtime_error("Provided PSLQ vector does not satisfy epsilon");

    if (idb >= 1)
    {
        if (r_count == 1)
            std::cout << "Stage 1: external/provided PSLQ result\n";
        std::cout << "real epsilon = " << error << std::endl;
        std::cout << "Stage 2-" << r_count << ": Normalization\n";
    }

    const real_t z_abs2_real = root_two_to_real(z.abs2());
    const int L1 = ceil(log2(z_abs2_real.get_d()));
    const double paper_bound_double = std::pow(2.0, r_delta * static_cast<double>(L1) / 2.0);
    const real_t paper_bound(paper_bound_double);
    const int paper_coordinate_bound = std::max(1, static_cast<int>(std::ceil(paper_bound_double)));
    const int coordinate_bound = r_max_coordinate > 0
                                     ? std::min(paper_coordinate_bound, r_max_coordinate)
                                     : paper_coordinate_bound;

    if (idb >= 1 && r_random_samples > 0)
    {
        std::cout << "Stage 2 randomized r search: L1 = " << L1
                  << ", delta = " << r_delta
                  << ", |a +/- b*sqrt(2)| bound ~= " << paper_bound
                  << ", coordinate bound = " << coordinate_bound
                  << ", samples = " << r_random_samples << std::endl;
    }

    Normalization normSolver(z, r_search_bound, r_random_samples, r_delta, r_max_coordinate);
    normSolver.solve();
    matrix2x2<mpz_class> result2 = normSolver.get_result();
    auto selected_r = normSolver.get_selected_r();
    const int max_sde = result2.max_sde_abs2();
    const real_t success_probability = normSolver.get_success_probability();
    const real_t estimated_expected_t_count = normSolver.get_estimated_expected_t_count();
    if (idb >= 1)
    {
        std::cout << "Selected normalization r = " << selected_r[0] << " + "
                  << selected_r[1] << "*sqrt(2)" << std::endl;
        std::cout << "success_probability = " << success_probability << std::endl;
        std::cout << "estimated_expected_t_count = " << estimated_expected_t_count << std::endl;
    }
    if (idb >= 2)
    {
        std::cout << "normalized matrix:\n" << result2 << std::endl;
        std::cout << "denominator exponent = " << result2.de << std::endl;
        std::cout << "max_sde_abs2 = " << max_sde << std::endl;
        std::cout << "is_unitary = " << result2.is_unitary() << std::endl;
        std::cout << "det_power = " << result2.det_power() << std::endl;
    }

    if (max_sde_for_decompose >= 0 && max_sde > max_sde_for_decompose)
    {
        if (idb >= 1)
            std::cout << "Skip decomposition: max_sde_abs2 " << max_sde
                      << " exceeds limit " << max_sde_for_decompose << std::endl;
        throw std::runtime_error("No valid r normalization/decomposition candidate found");
    }

    if (idb >= 1)
        std::cout << "Stage 3-" << r_count << ": Decomposition\n";

    circuit cir = exactDecomposer::decompose(result2);
    best_cir = cir;
    const int raw_t_count = count_t(cir);
    const real_t expected_t_count = real_t(raw_t_count) / success_probability;
    if (idb >= 1)
    {
        std::cout << "selected_raw_t_count = " << raw_t_count << std::endl;
        std::cout << "selected_success_probability = " << success_probability << std::endl;
        std::cout << "selected_expected_t_count = " << expected_t_count << std::endl;
    }
}

mpf_class RUS::parse_theta(const std::string &theta_str)
{
    if (theta_str.empty())
        return mpf_class(0);
    std::size_t found = theta_str.find("pi");
    if (found != std::string::npos)
    {
        std::string str_without_pi = theta_str.substr(0, found);
        if (found < theta_str.size() - 2)
            str_without_pi += theta_str.substr(found + 2);
        std::size_t found_div = str_without_pi.find("/");
        if (found_div != std::string::npos)
        {
            auto num_str = str_without_pi.substr(0, found_div);
            auto den_str = str_without_pi.substr(found_div + 1);
            mpf_class numerator = num_str.size() == 0 ? mpf_class(1) : mpf_class(num_str);
            mpf_class denominator = den_str.size() == 0 ? mpf_class(1) : mpf_class(den_str);
            return (numerator / denominator) * high_precision_pi();
        }
        else if (str_without_pi.empty())
            return mpf_class(1) * high_precision_pi();
        else
            return mpf_class(str_without_pi) * high_precision_pi();
    }
    return mpf_class(theta_str);
}

std::vector<std::complex<mpf_class>> RUS::create_vector(const double &theta)
{
    return create_vector(mpf_class(theta));
}

std::vector<std::complex<mpf_class>> RUS::create_vector(const mpf_class &theta)
{
    std::vector<std::complex<mpf_class>> v;
    for (size_t i = 0; i < 4; i++)
    {
        mpf_class x = theta / 2 + i * high_precision_pi() / 4;
        mpf_class y;

        y = sin(x);
        v.push_back(y);
    }
    return v;
}

Normalization::OmegaRing RUS::create_omega_ring(const std::vector<std::complex<mpf_class>> &v)
{
    std::vector<mpz_class> vz;
    for (auto &z : v)
    {
        vz.push_back(mpz_class(z.real()));
    }
    return Normalization::OmegaRing(vz[0], vz[1], vz[2], vz[3]);
}

real_t RUS::root_two_to_real(const Normalization::RootTwoRing &r)
{
    return to_real(r[0]) + to_real(r[1]) * SQRT2;
}

Normalization::OmegaRing RUS::scale_by_root_two_ring(const Normalization::OmegaRing &z, int a, int b)
{
    Normalization::OmegaRing scale(int_t(a), int_t(b), int_t(0), int_t(-b));
    return z * scale;
}

std::function<real_t(const PslqComplex::Complex &min_y_val, const PslqComplex::ComplexVector &b_col)> RUS::gen_error_function(const mpf_class &theta)
{
    return [theta](const std::complex<mpf_class> &min_y_val, const std::vector<std::complex<mpf_class>> &b_col) -> mpf_class
    {
        Normalization::OmegaRing z = create_omega_ring(b_col);
        auto cz = omega_ring_to_complex(z);
        return abs(2 * ((decltype(cz)(cos(theta / 2), sin(theta / 2))) * cz).imag() / abs(cz));
    };
}

mpf_class RUS::sin(const mpf_class &theta)
{
    mpf_class x = theta;
    mpf_class y;

    mpfr_t xx;
    mpfr_t yy;
    mpfr_init2(xx, HIGH_PRECISION_BITS);
    mpfr_init2(yy, HIGH_PRECISION_BITS);

    mpfr_set_f(xx, x.get_mpf_t(), MPFR_RNDN);
    mpfr_sin(yy, xx, MPFR_RNDN);

    mpfr_get_f(y.get_mpf_t(), yy, MPFR_RNDN);

    mpfr_clear(xx);
    mpfr_clear(yy);

    return y;
}

mpf_class RUS::cos(const mpf_class &theta)
{
    mpf_class x = theta;
    mpf_class y;

    mpfr_t xx;
    mpfr_t yy;
    mpfr_init2(xx, HIGH_PRECISION_BITS);
    mpfr_init2(yy, HIGH_PRECISION_BITS);

    mpfr_set_f(xx, x.get_mpf_t(), MPFR_RNDN);
    mpfr_cos(yy, xx, MPFR_RNDN);

    mpfr_get_f(y.get_mpf_t(), yy, MPFR_RNDN);

    mpfr_clear(xx);
    mpfr_clear(yy);

    return y;
}

int RUS::count_t(const circuit &cir)
{
    std::ostringstream oss;
    cir.toStream(oss);
    const std::string str = oss.str();
    return std::count(str.cbegin(), str.cend(), 'T');
}

int RUS::count_gate(const circuit &cir)
{
    std::ostringstream oss;
    cir.toStream(oss);
    const std::string str = oss.str();
    return std::count(str.cbegin(), str.cend(), '\n');
}

void QasmGenerator::to_qasm(circuit &cir, std::ostream &os, std::string qbit_def, bool without_header)
{
    if (!without_header)
    {
        os << "OPENQASM 2.0;\n";
        os << "include \"qelib1.inc\";\n\n";
    }
    if (qbit_def.empty())
    {
        os << "qreg q[1];\n";
        qbit_def = "q[0]";
    }
    if (cir.size() == 0 || (cir.size() == 1 && cir[0] == gateLibrary::Id))
    {
        os << "id " << qbit_def << ";\n";
        return;
    }
    auto name_qasm = gen_name_qasm();
    fill_in_gatename(name_qasm, qbit_def);

    for (size_t i = 0; i < cir.size(); i++)
    {
        if (cir[i] == gateLibrary::Id)
            continue;
        if (cir[i] >= gateLibrary::GLw1 && cir[i] <= gateLibrary::GLw7)
            throw std::runtime_error("Unsupported gate in QASM: " + std::to_string(cir[i]));
        os << name_qasm[cir[i]];
    }
}

void QasmGenerator::to_rus_qasm(circuit &cir, std::ostream &os, std::string qbit_def, std::string ancil_def, bool without_header, bool with_tail_syntax)
{
    if (!without_header)
    {
        os << "OPENQASM 2.0;\n";
        os << "include \"qelib1.inc\";\n\n";
    }
    if (qbit_def.empty())
    {
        os << "qreg q[1];\n";
        qbit_def = "q[0]";
    }
    if (ancil_def.empty())
    {
        os << "qreg a[1];\n";
        ancil_def = "a[0]";
    }
    if (cir.size() == 0 || (cir.size() == 1 && cir[0] == gateLibrary::Id))
    {
        os << "id " << qbit_def << ";\n";
        return;
    }

    os << "cx " << qbit_def << "," << ancil_def << ";\n";
    to_qasm(cir, os, ancil_def, true);
    os << "cx " << qbit_def << "," << ancil_def << ";\n";
    if (with_tail_syntax)
        os << "rus " << ancil_def << "==0;";
    else
        os << "// only valid when measure " << ancil_def << " == 0";
}

std::vector<std::string> QasmGenerator::gen_name_qasm()
{
    std::vector<std::string> name_qasm(gateLibrary::GLw7 + 10);

    name_qasm[gateLibrary::Id] = "id __gate_name__;";
    name_qasm[gateLibrary::T] = "t __gate_name__;";
    name_qasm[gateLibrary::P] = "s __gate_name__;";
    name_qasm[gateLibrary::TP] = "tdg __gate_name__;z __gate_name__;";
    name_qasm[gateLibrary::Z] = "z __gate_name__;";
    name_qasm[gateLibrary::TZ] = "t __gate_name__;z __gate_name__;";
    name_qasm[gateLibrary::Pd] = "sdg __gate_name__;";
    name_qasm[gateLibrary::Td] = "tdg __gate_name__;";
    name_qasm[gateLibrary::H] = "h __gate_name__;";
    name_qasm[gateLibrary::X] = "x __gate_name__;";
    name_qasm[gateLibrary::Y] = "y __gate_name__;";
    for (int i = 1; i < 8; i++)
    {
        std::stringstream ss;
        ss << "GLw" << i << " __gate_name__"
           << ";";
        name_qasm[(gateLibrary::GLw1 - 1 + i)] = ss.str();
    }
    return name_qasm;
}

void QasmGenerator::fill_in_gatename(std::vector<std::string> &name_qasm, const std::string &gate_name)
{
    for (size_t i = 0; i < name_qasm.size(); i++)
    {
        std::string &str = name_qasm[i];

        size_t pos;
        while (pos = str.find("__gate_name__"), pos != std::string::npos)
            str.replace(pos, 13, gate_name);

        str = split_by_semicolon(str);
    }
}

std::string QasmGenerator::split_by_semicolon(const std::string &str)
{
    std::string res;
    std::string s = str;
    size_t pos = 0;
    while ((pos = s.find(";")) != std::string::npos)
    {
        std::string token = s.substr(0, pos);
        res = res + token + ";\n";
        s.erase(0, pos + 1);
    }
    return res;
}
