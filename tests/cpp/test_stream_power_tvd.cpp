// test_stream_power_tvd.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// Explicit D8 river incision and the fluvial Courant number
// (src/cpu/lsdtt_stream_power_tvd_cpu.hpp).
//
//   W0  the Courant report on a tilted plane, where every column drains straight
//       south and the drainage area of row r is known exactly: C = c dt / dx with
//       c = n K a^m S^(n-1); and run_lem_step reports the same number without
//       changing the implicit step.

#include <algorithm>
#include <cmath>
#include <cstring>
#include <functional>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "lsdtt_lem_cpu.hpp"
#include "lsdtt_raster_cpu.hpp"
#include "lsdtt_stream_power_cpu.hpp"
#include "lsdtt_stream_power_tvd_cpu.hpp"

using namespace lsdtt;

namespace
{
int g_checks = 0, g_failures = 0;
void check(bool ok, const std::string& what)
{
    ++g_checks;
    if (!ok) ++g_failures;
    std::cout << (ok ? "  ok    " : "  FAIL  ") << what << "\n";
}
std::string num(double v) { std::ostringstream s; s.precision(10); s << v; return s.str(); }

lsdtt_raster_cpu raster(int nr, int nc, double dx, std::vector<float> z)
{
    lsdtt_raster_meta m;
    m.n_rows = nr; m.n_cols = nc; m.cell_size = dx; m.no_data_value = -9999.0;
    std::vector<std::uint8_t> mask(z.size(), 1u);
    return lsdtt_raster_cpu(std::move(z), std::move(mask), m);
}

// A plane falling to the south at slope S; the south row is the open edge.
constexpr int NR = 40, NC = 7;
constexpr double DX = 10.0, S = 0.05;
const std::string BC = "nnon";
lsdtt_raster_cpu plane()
{
    std::vector<float> z(NR * NC);
    for (int r = 0; r < NR; ++r)
        for (int c = 0; c < NC; ++c)
            z[static_cast<std::size_t>(r) * NC + c] = static_cast<float>(S * DX * (NR - 1 - r));
    return raster(NR, NC, DX, z);
}
lsdtt_flowinfo d8(const lsdtt_raster_cpu& dem)
{
    lsdtt_flowinfo_options o;
    o.boundary_conditions = BC;
    o.interior_nodata_is_outlet = true;
    o.allow_pits_as_outlets = true;
    return lsdtt_flowinfo(dem.get_data_array(), dem.get_mask_array(), dem.get_meta(), o);
}
} // namespace

int main()
{
    std::cout << "=== Explicit D8 river incision ===\n";

    std::cout << "-- W0: the fluvial Courant number --\n";
    {
        const lsdtt_raster_cpu dem = plane();
        const lsdtt_flowinfo flow = d8(dem);
        // The cell just above the outlet row drains NR - 1 cells: specific area
        // a = (NR - 1) dx. Every interior cell erodes.
        const double K = 1.5e-2, m = 0.5, dt = 100.0;   // C_max about 3 at n = 1
        const double a_max = (NR - 1) * DX;
        for (const double n : {1.0, 2.0, 0.7})
        {
            const lsdtt_fluvial_courant_report rep = compute_d8_fluvial_courant(
                dem, flow, static_cast<float>(K), static_cast<float>(m), static_cast<float>(n),
                static_cast<float>(dt), 0.0f, true, 1e-4f, 1, BC);
            const double exact = n * K * std::pow(a_max, m) * std::pow(S, n - 1.0) * dt / DX;
            check(std::fabs(rep.max_courant_number - exact) < 1e-6 * exact,
                  "n = " + num(n) + ": max C = " + num(rep.max_courant_number) + ", exact " + num(exact));
            check(rep.n_incising_cells == (NR - 1) * NC,
                  "n = " + num(n) + ": every non-outlet cell incises (" + num(rep.n_incising_cells) + ")");
            // C exceeds 1 where n K a^m S^(n-1) dt / dx > 1: a > (dx / (n K S^(n-1) dt))^(1/m).
            const double a_one = std::pow(DX / (n * K * std::pow(S, n - 1.0) * dt), 1.0 / m);
            std::int64_t expect = 0;
            for (int r = 0; r < NR - 1; ++r)
                if ((r + 1) * DX > a_one) expect += NC;
            check(rep.n_courant_above_one == expect,
                  "n = " + num(n) + ": cells with C > 1: " + num(rep.n_courant_above_one) + ", expected " + num(expect));
        }
        // The threshold removes cells exactly as the kernel's does.
        const lsdtt_fluvial_courant_report thr = compute_d8_fluvial_courant(
            dem, flow, 2e-4f, 0.5f, 1.0f, 100.0f, static_cast<float>(20.5 * DX), true, 1e-4f, 1, BC);
        check(thr.n_incising_cells == (NR - 1 - 20) * NC, "the incision threshold removes the upper 20 rows");

        // run_lem_step reports it, and the implicit step itself is unchanged.
        lsdtt_lem_options o;
        o.erodibility = 2e-4f; o.m_exponent = 0.5f; o.n_exponent = 1.0f; o.timestep = 100.0f;
        o.enable_uplift = false; o.enable_hillslope_transport = false;
        o.boundary_conditions = BC; o.n_threads = 1;
        const auto flats = build_boundary_flats(dem, BC);
        const auto [z1, stats] = run_lem_step(dem, o, flats);
        check(std::fabs(stats.fluvial_max_courant_number - 2e-4 * std::sqrt(a_max) * 100.0 / DX) < 1e-6,
              "run_lem_step reports max C = " + num(stats.fluvial_max_courant_number));
        lsdtt_raster_cpu direct = compute_d8_stream_power_incision(
            dem, flow, 2e-4f, 0.5f, 1.0f, 100.0f, 0.0f, true, o.slope_clamp, 1, BC);
        for (std::int64_t f : flats) direct.get_data()[static_cast<std::size_t>(f)] = dem.get_data()[static_cast<std::size_t>(f)];
        check(std::memcmp(z1.get_data().data(), direct.get_data().data(), z1.get_data().size() * sizeof(float)) == 0,
              "the implicit step is bitwise the direct kernel call");
        lsdtt_lem_options off = o;
        off.enable_d8_fluvial_erosion = false;
        check(run_lem_step(dem, off, flats).second.fluvial_max_courant_number == 0.0,
              "no fluvial step, no Courant number");
    }

    // -------------------------------------------------------------------------
    // A one-row channel draining west to an open edge, with K chosen per cell so
    // that K a^m = c everywhere: dchi = dx c^(-1/n) is uniform.
    // -------------------------------------------------------------------------
    struct line
    {
        int N;
        double dx, c, n;
        lsdtt_raster_cpu dem;      // routing surface: rises steadily away from the outlet
        std::vector<float> K;
        std::vector<double> chi;   // chi of each cell, exactly as the kernel builds it
        std::vector<double> z;     // start state
    };
    // K a^m = c on every cell (to float precision); chi is accumulated from the
    // kernel's own dchi = dx (K a^m)^(-1/n), so profiles in chi are exact for it.
    // n is used as the kernel sees it: (double)(float)n.
    auto make_line = [](int N, double dx, double c, double n_in, const std::function<double(double, int)>& profile)
    {
        const double n = static_cast<double>(static_cast<float>(n_in));
        std::vector<float> zr(N);
        for (int j = 0; j < N; ++j) zr[j] = static_cast<float>(j);
        line L{N, dx, c, n, raster(1, N, dx, zr), {}, std::vector<double>(N, 0.0), std::vector<double>(N, 0.0)};
        lsdtt_flowinfo_options o;
        o.boundary_conditions = "nnno";
        o.allow_pits_as_outlets = true;
        lsdtt_flowinfo f(L.dem.get_data_array(), L.dem.get_mask_array(), L.dem.get_meta(), o);
        const std::vector<double> A = compute_d8_stream_power_drainage_area(L.dem, f, 1, "nnno");
        L.K.resize(N);
        for (int j = 0; j < N; ++j)
            L.K[j] = static_cast<float>(c / std::sqrt(A[j] / dx));   // m = 0.5, specific area
        for (int j = 1; j < N; ++j)
        {
            const double kam = static_cast<double>(L.K[j]) * std::pow(A[j] / dx, 0.5);
            L.chi[j] = L.chi[j - 1] + dx * std::pow(kam, -1.0 / n);
        }
        for (int j = 0; j < N; ++j) L.z[j] = profile(L.chi[j], j);
        return L;
    };
    auto line_flow = [](const line& L)
    {
        lsdtt_flowinfo_options o;
        o.boundary_conditions = "nnno";
        o.allow_pits_as_outlets = true;
        return lsdtt_flowinfo(L.dem.get_data_array(), L.dem.get_mask_array(), L.dem.get_meta(), o);
    };
    // One TVD call of length dt on the line, from state z, with uniform forcing U.
    auto tvd_call = [](const line& L, const lsdtt_flowinfo& f, std::vector<double>& z, double dt, double U,
                       flux_limiter lim, double safety = 0.9, int threads = 1)
    {
        std::vector<double> rate(L.N, U);
        rate[0] = 0.0;                                       // the outlet is fixed
        lsdtt_stream_power_tvd_options o;
        o.cfl_safety = safety; o.limiter = lim; o.n_threads = threads;
        return compute_d8_stream_power_incision_tvd(
            z, L.dem, f, 1.0f, 0.5f, static_cast<float>(L.n), dt, 0.0f, true, 1e-9f, 1, "nnno",
            L.K, false, 1.0f, rate, {}, o);
    };
    // Width and position of a slope break: the spread of |S_{j+1} - S_j| in cells.
    auto break_moments = [](const std::vector<double>& z, double dx, double& centre, double& sd)
    {
        double w = 0.0, mu = 0.0, m2 = 0.0;
        for (std::size_t j = 1; j + 1 < z.size(); ++j)
        {
            const double jump = std::fabs((z[j + 1] - z[j]) - (z[j] - z[j - 1])) / dx;
            w += jump; mu += jump * j; m2 += jump * double(j) * j;
        }
        centre = mu / w;
        sd = std::sqrt(std::max(0.0, m2 / w - centre * centre));
    };

    std::cout << "-- W1: a slope break travels at c, n = 1 (C = 10 per call) --\n";
    {
        // The break starts sharp at chi = T0 (40 cells up), so the boundary does not
        // cut its early spread: exact profile at time t is U2 chi below chi = t and
        // U1 chi + (U2 - U1) t above.
        constexpr int N = 440;
        const double dx = 10.0, c = 0.1, U1 = 1e-4, U2 = 5e-4, dchi = dx / c, T0 = 40.0 * dchi;
        auto exact = [&](double chi, double t) { return chi < t ? U2 * chi : U1 * chi + (U2 - U1) * t; };
        const line L = make_line(N, dx, c, 1.0, [&](double chi, int) { return exact(chi, T0); });
        const lsdtt_flowinfo f = line_flow(L);
        const double dt = 10.0 * dchi;            // C = 10
        const flux_limiter lims[] = {flux_limiter::van_leer, flux_limiter::minmod, flux_limiter::mc,
                                     flux_limiter::superbee, flux_limiter::upwind};
        for (const flux_limiter lim : lims)
        {
            std::vector<double> z = L.z;
            double centre[2] = {0.0, 0.0}, sd[2] = {1.0, 1.0};
            lsdtt_stream_power_tvd_result r{};
            for (int k = 1; k <= 20; ++k)
            {
                r = tvd_call(L, f, z, dt, U2, lim);
                if (k == 10) break_moments(z, dx, centre[0], sd[0]);
            }
            break_moments(z, dx, centre[1], sd[1]);
            const double growth = std::log(sd[1] / sd[0]) / std::log(2.0);
            const std::string name = name_of(lim);
            check(std::fabs(centre[0] - 140.0) < 4.0 && std::fabs(centre[1] - 240.0) < 4.0,
                  name + ": break at " + num(centre[0]) + " and " + num(centre[1]) + " cells (exact 140, 240)");
            if (lim == flux_limiter::upwind)
            {
                // First-order upwind: variance (1 - nu) X cells^2, exactly, for constant c.
                const double nu = (dt / r.n_substeps) / dchi;
                const double ratio = sd[1] * sd[1] / ((1.0 - nu) * 200.0);
                check(std::fabs(ratio - 1.0) < 0.03, "upwind: variance / (1 - nu) X = " + num(ratio)
                      + " (nu " + num(nu) + ", width " + num(sd[1]) + " cells at X = 200)");
            }
            else
                check(growth < 0.4 && sd[1] < 5.0, name + ": width " + num(sd[0]) + " -> " + num(sd[1])
                      + " cells, growth exponent " + num(growth) + " (first order: 0.5)");
            // the reach below the break is the new steady state, the reach above unchanged
            // Away from the break (more than 12 widths) the profile is exact.
            const double T = T0 + 20.0 * dt;
            double err = 0.0;
            for (int j = 1; j < N - 1; ++j)
                if (std::fabs(j - 240.0) > 12.0 * std::max(sd[1], 1.0))
                    err = std::max(err, std::fabs(z[j] - exact(L.chi[j], T)));
            check(err < 1e-10, name + ": away from the break the profile is exact (" + num(err) + " m)");
            if (lim == flux_limiter::van_leer)
                check(r.n_substeps == 12 && std::fabs(r.max_courant_number_at_dt - 10.0) < 1e-5,
                      "12 substeps for C = 10 at safety 0.9, and C reported as " + num(r.max_courant_number_at_dt));
        }

        // The implicit kernel on the same line: variance (1 + C) X, exactly (C = 10).
        std::vector<float> zf(L.z.begin(), L.z.end());
        lsdtt_raster_cpu zr = raster(1, N, dx, zf);
        for (int k = 0; k < 20; ++k)
        {
            for (int j = 1; j < N; ++j) zr.get_data()[j] += static_cast<float>(U2 * dt);
            zr = compute_d8_stream_power_incision(zr, f, 1.0f, 0.5f, 1.0f, static_cast<float>(dt), 0.0f,
                                                  true, 1e-9f, 1, "nnno", L.K);
        }
        std::vector<double> zi(zr.get_data().begin(), zr.get_data().end());
        double ci, si, c0, s0;
        break_moments(L.z, dx, c0, s0);
        break_moments(zi, dx, ci, si);
        check(std::fabs((si * si - s0 * s0) / (11.0 * 200.0) - 1.0) < 0.03,
              "implicit, C = 10: variance gained / (1 + C) X = " + num((si * si - s0 * s0) / 2200.0)
              + " (width " + num(si) + " cells, break at " + num(ci) + ")");
    }

    std::cout << "-- W2: no pits, a gentle reach above a fixed outlet, n = 0.7, 1, 1.5, base level 0 and 1000 m --\n";
    for (const double base : {0.0, 1000.0})
    for (const double n : {0.7, 1.0, 1.5})
    {
        constexpr int N = 120;
        const double dx = 10.0, c = 0.05;
        std::vector<double> z0(N, 0.0);
        for (int j = 1; j < N; ++j)
            z0[j] = z0[j - 1] + dx * (j < 20 ? 1e-3 : (j < 60 ? 0.3 : (j < 61 ? 2.0 : 0.05)));
        const line L = make_line(N, dx, c, n, [&](double, int j) { return base + z0[j]; });
        const lsdtt_flowinfo f = line_flow(L);
        std::vector<double> z = L.z;
        bool monotone = true, finite = true;
        std::int64_t clamps = 0;
        for (int k = 0; k < 200; ++k)
        {
            const auto r = tvd_call(L, f, z, 50.0, 0.0, flux_limiter::van_leer);
            clamps += r.n_no_deposition_clamps;
            for (int j = 1; j < N; ++j) { monotone = monotone && z[j] >= z[j - 1]; finite = finite && std::isfinite(z[j]); }
        }
        check(monotone && finite, "base " + num(base) + " m, n = " + num(n) + ": every link still falls toward the outlet after 200 calls"
              + " (no-deposition clamps " + num(static_cast<double>(clamps)) + ")");
    }

    std::cout << "-- W3: the steady state is a fixed point (double, fixed outlets) --\n";
    {
        // A 2-D network: a plane with noise, routed by D8 (diagonal links included).
        constexpr int R = 30, C2 = 24;
        std::vector<float> zf(R * C2);
        for (int r = 0; r < R; ++r)
            for (int c = 0; c < C2; ++c)
                zf[static_cast<std::size_t>(r) * C2 + c] = static_cast<float>(
                    0.04 * 10.0 * (R - 1 - r) + 1.5 * std::sin(0.37 * c) * std::sin(0.23 * r) + 0.3 * std::sin(1.7 * c + 0.9 * r));
        const lsdtt_raster_cpu dem = raster(R, C2, 10.0, zf);
        lsdtt_flowinfo_options o;
        o.boundary_conditions = "nnon";
        o.allow_pits_as_outlets = true;
        o.interior_nodata_is_outlet = true;
        const lsdtt_flowinfo f(dem.get_data_array(), dem.get_mask_array(), dem.get_meta(), o);
        const std::vector<double> A = compute_d8_stream_power_drainage_area(dem, f, 1, "nnon");
        std::vector<float> Kf(R * C2);
        for (std::size_t i = 0; i < Kf.size(); ++i) Kf[i] = static_cast<float>(2e-4 * (1.0 + 0.5 * std::sin(0.3 * double(i))));
        const double U = 4e-4;
        for (const double n_in : {1.0, 1.5, 0.7})
        {
            const double n = static_cast<double>(static_cast<float>(n_in));   // as the kernel sees it
            // z_c = z_d + U^(1/n) dchi_d, built from the outlets up.
            std::vector<double> z(R * C2, 0.0);
            const auto& topo = f.topological_order();
            for (std::size_t q = topo.size(); q-- > 0;)
            {
                const std::int64_t i = topo[q];
                if (f.is_outlet_unchecked(i)) continue;
                const std::int64_t d = f.receiver_of_unchecked(i);
                const double L = (f.receiver_dir_of_unchecked(i) & 1u) ? 10.0 * std::sqrt(2.0) : 10.0;
                const double kam = static_cast<double>(Kf[static_cast<std::size_t>(i)]) * std::pow(A[static_cast<std::size_t>(i)] / 10.0, 0.5);
                z[static_cast<std::size_t>(i)] = z[static_cast<std::size_t>(d)] + std::pow(U, 1.0 / n) * L * std::pow(kam, -1.0 / n);
            }
            const std::vector<double> z_steady = z;
            double relief = 0.0;
            for (double v : z) relief = std::max(relief, v);
            std::vector<double> rate(R * C2, U);
            std::vector<std::int64_t> fixed;
            for (std::int64_t i = 0; i < R * C2; ++i)
                if (f.is_outlet_unchecked(i)) { rate[static_cast<std::size_t>(i)] = 0.0; fixed.push_back(i); }
            lsdtt_stream_power_tvd_options to;
            to.n_threads = 1;
            const auto r = compute_d8_stream_power_incision_tvd(
                z, dem, f, 1.0f, 0.5f, static_cast<float>(n), 500.0, 0.0f, true, 1e-6f, 1, "nnon",
                Kf, false, 1.0f, rate, fixed, to);
            double worst = 0.0;
            for (std::size_t i = 0; i < z.size(); ++i) worst = std::max(worst, std::fabs(z[i] - z_steady[i]));
            check(worst <= 1e-11 * relief, "n = " + num(n) + ": max |dz| after 500 yr = " + num(worst)
                  + " m (relief " + num(relief) + " m, " + num(static_cast<double>(r.n_substeps)) + " substeps)");
        }
    }

    std::cout << "-- W4: refusals, and the thread count does not change a bit --\n";
    {
        const line L = make_line(60, 10.0, 0.08, 1.5,
            [](double, int j) { return j == 0 ? 0.0 : 0.02 * 10.0 * j + 0.3 * std::sin(0.8 * j); });
        const lsdtt_flowinfo f = line_flow(L);
        bool threw = false;
        try { std::vector<double> z = L.z; (void)tvd_call(L, f, z, 100.0, 0.0, flux_limiter::van_leer, 1.5); }
        catch (const std::invalid_argument&) { threw = true; }
        check(threw, "cfl_safety 1.5 is refused");
        std::vector<double> z1 = L.z, z4 = L.z, z3 = L.z;
        (void)tvd_call(L, f, z1, 400.0, 1e-4, flux_limiter::van_leer, 0.9, 1);
        (void)tvd_call(L, f, z4, 400.0, 1e-4, flux_limiter::van_leer, 0.9, 4);
        (void)tvd_call(L, f, z3, 400.0, 1e-4, flux_limiter::van_leer, 0.9, 3);
        check(z1 == z4 && z1 == z3, "1, 3 and 4 threads give identical bytes");
    }

    std::cout << "-- W5: run_lem_step with fluvial_incision_algorithm_choice tvd --\n";
    {
        const lsdtt_raster_cpu dem = plane();
        const lsdtt_flowinfo flow = d8(dem);
        lsdtt_lem_options o;
        o.erodibility = 1.5e-2f; o.m_exponent = 0.5f; o.n_exponent = 1.0f; o.timestep = 100.0f;
        o.uplift_rate = 1e-3f; o.enable_uplift = true; o.enable_hillslope_transport = false;
        o.baselevel_fall_rate = 2e-4f;
        o.boundary_conditions = BC; o.n_threads = 1;
        o.fluvial_incision_algorithm_choice = fluvial_incision_algorithm::tvd;
        o.fluvial_flux_limiter = flux_limiter::minmod;
        o.fluvial_cfl_safety = 0.8;
        const auto flats = build_boundary_flats(dem, BC);
        const auto [z1, stats] = run_lem_step(dem, o, flats);

        // The same step by hand: forcing U everywhere, minus the fall on base level.
        // The options hold floats; the LEM widens them, as here.
        std::vector<double> rate(NR * NC, static_cast<double>(1e-3f));
        for (std::int64_t f : flats) rate[static_cast<std::size_t>(f)] = -static_cast<double>(2e-4f);
        std::vector<double> z(dem.get_data().begin(), dem.get_data().end());
        lsdtt_stream_power_tvd_options to;
        to.cfl_safety = 0.8; to.limiter = flux_limiter::minmod; to.n_threads = 1;
        const auto r = compute_d8_stream_power_incision_tvd(
            z, dem, flow, 1.5e-2f, 0.5f, 1.0f, 100.0, 0.0f, true, o.slope_clamp, 1, BC,
            {}, false, 1.0f, rate, flats, to);
        bool same = true;
        for (std::size_t i = 0; i < z.size(); ++i)
            same = same && z1.get_data()[i] == static_cast<float>(z[i]);
        check(same, "the LEM step is the kernel with uplift and base-level fall as rates");
        check(stats.fluvial_n_substeps == r.n_substeps && r.n_substeps == 4
              && stats.fluvial_max_courant_number == r.max_courant_number_at_dt
              && stats.fluvial_courant_above_one == r.n_courant_above_one,
              "the step stats carry " + num(stats.fluvial_n_substeps) + " substeps and C = "
              + num(stats.fluvial_max_courant_number));
        lsdtt_lem_options dinf = o;
        dinf.enable_d8_fluvial_erosion = false;
        dinf.enable_dinf_fluvial_erosion = true;
        bool threw = false;
        try { (void)run_lem_step(dem, dinf, flats); } catch (const std::invalid_argument&) { threw = true; }
        check(threw, "tvd with D-infinity routing is refused");
    }

    std::cout << "\n" << (g_checks - g_failures) << " / " << g_checks << " checks passed\n";
    return g_failures == 0 ? 0 : 1;
}
