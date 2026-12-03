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

#include <cmath>
#include <cstring>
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

    std::cout << "\n" << (g_checks - g_failures) << " / " << g_checks << " checks passed\n";
    return g_failures == 0 ? 0 : 1;
}
