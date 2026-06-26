#include <numeric>
#include <iostream>
#include <gmpxx.h>
#include <complex>
#include <random>
#include <cassert>
#include <map>
#include <set>
#include <algorithm>
#include <limits>

#include "numeric_definition.h"
#include "rint.h"
#include "../appr/normsolver.h"
#include "../es/exactdecomposer.h"
#include "normalization.h"

int_t pow(int_t base, int_t exp)
{
    int_t result = 1;
    while (exp)
    {
        if (exp % 2 == int_t(1))
            result *= base;
        exp >>= 1;
        base *= base;
    }
    return result;
}

Normalization::Normalization(const OmegaRing &z_poly) : z_poly(z_poly),
                                                        L1(ceil(log2(RootTwoToReal(z_poly.abs2()).get_d()))),
                                                        ita(L1 - log2(RootTwoToReal(z_poly.abs2()).get_d())),
                                                        R0(ceil(
                                                            log2(
                                                                real_t(real_t(
                                                                           RootTwoToReal(z_poly.g_conjugate().abs2()) / RootTwoToReal(z_poly.abs2())) *
                                                                       L1 * L1 * NU * NU)
                                                                    .get_d()) /
                                                            2)),
                                                        r_dot_upper_bound(pow(2, real_t((R0 + ita) / 2).get_d())),
                                                        x_min((1 - 1 / (2 * real_t(L1))) * r_dot_upper_bound),
                                                        x_max(r_dot_upper_bound),
                                                        r(RootTwoRing(0, 0)),
                                                        Lr(0),
                                                        success_probability(0),
                                                        estimated_expected_t_count(0),
                                                        r_search_bound(0),
                                                        r_random_samples(0),
                                                        r_delta(0.1),
                                                        r_max_coordinate(64)
{
}

Normalization::Normalization(const OmegaRing &z_poly, int r_search_bound_value, int r_random_samples_value,
                             double r_delta_value, int r_max_coordinate_value)
    : Normalization(z_poly)
{
    r_search_bound = r_search_bound_value;
    r_random_samples = r_random_samples_value;
    r_delta = r_delta_value;
    r_max_coordinate = r_max_coordinate_value;
}

matrix2x2<int_t> Normalization::get_result() const
{
    assert(Lr >= 0);
    return matrix2x2<int_t>(
        res_z, res_y,
        -res_y.conjugate(), res_z.conjugate(),
        Lr.get_d());
}

real_t Normalization::get_success_probability() const
{
    return success_probability;
}

real_t Normalization::get_estimated_expected_t_count() const
{
    return estimated_expected_t_count;
}

Normalization::RootTwoRing Normalization::get_selected_r() const
{
    return r;
}

void Normalization::solve()
{
    auto candidates = build_r_candidates();
    normSolver ns;
    CandidateResult best;
    bool found = false;

    for (const auto &candidate_r : candidates)
    {
        CandidateResult current;
        if (!try_solve_for_r(candidate_r, ns, current))
            continue;

        if (!found || current.estimated_expected_t_count < best.estimated_expected_t_count)
        {
            best = current;
            found = true;
        }
    }

    if (found)
    {
        r = best.r;
        Lr = best.Lr;
        res_y = best.y;
        res_z = best.rz;
        success_probability = best.success_probability;
        estimated_expected_t_count = best.estimated_expected_t_count;
        return;
    }

    res_y = solve_y();
    res_z = z_poly * r;
    const real_t rz_abs2 = RootTwoToReal(res_z.abs2());
    const real_t denominator = real_t(pow(int_t(2), Lr));
    success_probability = rz_abs2 / denominator;
    estimated_expected_t_count = real_t(get_result().max_sde_abs2()) / success_probability;
}

std::vector<Normalization::RootTwoRing> Normalization::build_r_candidates() const
{
    std::set<std::pair<std::string, std::string>> seen;
    std::vector<RootTwoRing> candidates;
    auto add_candidate = [&seen, &candidates](const RootTwoRing &candidate)
    {
        if (candidate[0] == 0 && candidate[1] == 0)
            return;
        auto key = std::make_pair(candidate[0].get_str(), candidate[1].get_str());
        if (seen.insert(key).second)
            candidates.push_back(candidate);
    };

    add_candidate(RootTwoRing(1, 0));

    for (int a = -r_search_bound; a <= r_search_bound; ++a)
        for (int b = -r_search_bound; b <= r_search_bound; ++b)
            add_candidate(RootTwoRing(int_t(a), int_t(b)));

    const double paper_bound_double = std::pow(2.0, r_delta * L1.get_d() / 2.0);
    const real_t paper_bound(paper_bound_double);
    const int paper_coordinate_bound = std::max(1, static_cast<int>(std::ceil(paper_bound_double)));
    const int coordinate_bound = r_max_coordinate > 0
                                     ? std::min(paper_coordinate_bound, r_max_coordinate)
                                     : paper_coordinate_bound;

    std::mt19937_64 generator(0x4e4f524dULL + static_cast<unsigned long long>(L1.get_ui()));
    std::uniform_int_distribution<int> distribution(-coordinate_bound, coordinate_bound);
    int accepted_random = 0;
    int random_trials = 0;
    const int max_random_trials = std::max(r_random_samples * 100, r_random_samples + 1000);
    while (accepted_random < r_random_samples && random_trials++ < max_random_trials)
    {
        int a = distribution(generator);
        int b = distribution(generator);
        if (a == 0 && b == 0)
            continue;

        const real_t plus = abs(real_t(a) + real_t(b) * SQRT2);
        const real_t minus = abs(real_t(a) - real_t(b) * SQRT2);
        if (plus > paper_bound || minus > paper_bound)
            continue;

        const size_t before = candidates.size();
        add_candidate(RootTwoRing(int_t(a), int_t(b)));
        if (candidates.size() != before)
            ++accepted_random;
    }

    return candidates;
}

bool Normalization::try_solve_for_r(const RootTwoRing &candidate_r, normSolver &ns, CandidateResult &result) const
{
    OmegaRing rz_poly = z_poly * candidate_r;
    RootTwoRing rz_abs2 = z_poly.abs2() * candidate_r.abs2();
    const double abs_sqr = RootTwoToReal(rz_abs2).get_d();
    if (!(abs_sqr > 0))
        return false;

    int_t candidate_Lr = ceil(log2(abs_sqr));
    RootTwoRing rhs = RootTwoRing(pow(int_t(2), candidate_Lr), 0) - rz_abs2;
    if (!simple_check_solvable(rhs))
        return false;

    OmegaRing y;
    if (!ns.solve(rhs, y))
        return false;

    matrix2x2<int_t> matrix(
        rz_poly, y,
        -y.conjugate(), rz_poly.conjugate(),
        candidate_Lr.get_d());

    const real_t success_p = RootTwoToReal(rz_abs2) / real_t(pow(int_t(2), candidate_Lr));
    const int max_sde = matrix.max_sde_abs2();
    result = {candidate_r, y, rz_poly, candidate_Lr, success_p, real_t(max_sde) / success_p, max_sde, matrix};
    return true;
}

Normalization::OmegaRing Normalization::solve_y()
{
    using std::abs;
    int_t max_try = 20;
    normSolver ns;
    OmegaRing y;
    while (--max_try >= 0)
    {
        RootTwoRing rz = build_norm_equation();
        // std::cout << "y^2 should be: " << rz << std::endl;
        // std::cout << "r is" << r << std::endl;

        if (!simple_check_solvable(rz))
            continue;

        if (ns.solve(rz, y))
        {
            return y;
        }
    }
    std::cerr << "Diverge" << std::endl;
    throw std::runtime_error("Diverge");
}
Normalization::RootTwoRing Normalization::build_norm_equation()
{
    int max_trial = 10;
    // r may not exist for Delta*delta = 2*r_dot_upper_bound * (x_max - x_min) < (1+\sqrt{2})^2
    while (!find_valid_r())
    {
        if (--max_trial < 0)
            throw std::runtime_error("No valid r found");
        x_min *= 2;
        x_max *= 2;
    }
    // std::cout << "r = " << r[0] << "+" << r[1] << "sqrt(2)" << std::endl;
    x_min *= 2;
    x_max *= 2;

    RootTwoRing rz = z_poly.abs2() * r.abs2();

    // assume it's small enough
    const double abs_sqr = RootTwoToReal(rz).get_d();
    Lr = ceil(log2(abs_sqr));
    rz = RootTwoRing(pow(2, Lr), 0) - rz;
    return rz;
}

// todo: r seems not so strict? Maybe we can use a better way to find r
bool Normalization::find_valid_r()
{
    // const real_t Delta = 2 * r_dot_upper_bound;
    real_t a_real = real_t(ceil((x_min + r_dot_upper_bound) / 2));
    real_t b_real = real_t(ceil((x_min - r_dot_upper_bound) / (2 * SQRT2)));
    assert(a_real.fits_sint_p());
    assert(b_real.fits_sint_p());
    int_t a = a_real.get_si();
    int_t b = b_real.get_si();

    r = RootTwoRing(a, b);

    if (in_range(r))
        return true;

    ++b;
    r = RootTwoRing(a, b);
    if (in_range(r))
        return true;

    --b;
    --a;

    r = RootTwoRing(a, b);
    if (in_range(r))
        return true;

    return false;
}

real_t Normalization::RootTwoToReal(const RootTwoRing &r) const
{
    return r[0] + r[1] * SQRT2;
}
