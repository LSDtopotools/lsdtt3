// test_cosmo_storage_well_mixed.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
//
// -----------------------------------------------------------------------------
// well_mixed storage model of the cosmogenic sand-storage tracer, against the
// published analytical solutions. A straight valley is built as a 3-row strip
// (middle row = channel, outlet on the west edge); flow lengths are the valley
// length per pixel.
//
//   R1  Lauer & Willenbring (2010), Neuse case 2 (in situ C-14 in sand, their
//       Tables 2-3): with their dimensional inputs the model's dimensionless
//       groups match Table 3 (L*, P*, D*, F* to its two figures; S* is not
//       asserted, their table's S* = 0.23 disagrees with its own
//       x_exchange / S_c = 0.24); at steady state the channel profile equals
//       their eq. 17 (tributaries + aggradation) and eq. 20 (production and
//       decay only; and with R* = 0), to 3e-3 relative at 760 pixels, with
//       the error falling by about half at 1520 pixels; the outlet loss
//       through the reach is about 30 % (their text); sand budget closes
//                                              (exact_solution, property)
//   R2  Pizzuto & Huffman (2025): exchange only (no aggradation, tributaries,
//       production or decay), L_s = 50 km, T_R = 1000 yr, 50 m pixels. A unit
//       pulse at x = 0: the cumulative arrival equals the integral of their
//       eq. 36 at x/L_s = 0.5, 1, 2, 3 and t/T_R = 0.5-6 (abs 5e-3); the
//       floodplain storage equals eq. 37 (rel 1e-2); a step to 0.3 from a
//       steady state at 1 follows eq. 38 (abs 5e-3)          (exact_solution)
//   Y   Yanites bucket: link store mass = sum w h l rho (1e-12); with uniform
//       production and no decay the network transit gain = P x stored
//       quartz (Little's law, their eq. 29), to 1e-9           (exact_solution)
//   N   out-of-range parameters are refused                      (negative)
//
// Usage: lsdtt-test-cosmo-storage-well-mixed
// -----------------------------------------------------------------------------

#include <cmath>
#include <iomanip>
#include <iostream>
#include <memory>
#include <string>
#include <vector>

#include "../../src/cpu/lsdtt_cosmo_storage_active_layer_cpu.hpp"
#include "../../src/cpu/lsdtt_cosmo_storage_well_mixed_cpu.hpp"
#include "cosmo_storage_test_network.hpp"

using namespace lsdtt;
using namespace lsdtt::cosmo_storage;

namespace
{

int g_checks = 0, g_failures = 0;

void check(bool ok, const std::string& what)
{
    ++g_checks;
    if (!ok) { ++g_failures; std::cerr << "FAIL: " << what << "\n"; }
}

bool close_rel(double a, double b, double tol)
{
    if (a == b) return true;
    return std::fabs(a - b) <= tol * std::max(std::fabs(a), std::fabs(b));
}

// A straight channel of n pixels, head at the east end. head_g_yr enters at
// the head pixel; lateral_g_yr enters at every channel pixel; all at
// concentration conc (slot c).
struct Chain
{
    lsdtt_raster_cpu dem;
    std::unique_ptr<lsdtt_flowinfo> flow;
    std::unique_ptr<lsdtt_junction_network_cpu> junctions;
    NetworkSources sources;
    std::vector<double> area, length;
    int n = 0;
    double dx = 0.0;
    std::int64_t pixel(int j) const { return static_cast<std::int64_t>(n) + (n - j); }   // j = 1 at the head
};

Chain make_chain(int n, double dx, double head_g_yr, double lateral_g_yr, int slot, double conc)
{
    Chain ch;
    ch.n = n;
    ch.dx = dx;
    lsdtt_raster_meta m;
    m.n_rows = 3; m.n_cols = n; m.cell_size = dx; m.x_min = 0.0; m.y_min = 0.0; m.no_data_value = -9999.0;
    m.set_default_synthetic_georeference();
    lsdtt_array2d<float> z(3, n, 0.0f);
    lsdtt_array2d<uint8_t> k(3, n, 1);
    for (int r = 0; r < 3; ++r)
        for (int c = 0; c < n; ++c) z(r, c) = static_cast<float>(0.001 * c * dx + (r == 1 ? 0.0 : 1.0));
    ch.dem = lsdtt_raster_cpu(std::move(z), std::move(k), m);
    lsdtt_flowinfo_options fo;
    fo.boundary_conditions = "nnnb";
    fo.build_topological_order = true;
    ch.flow = std::make_unique<lsdtt_flowinfo>(ch.dem.get_data_array(), ch.dem.get_mask_array(), m, fo);
    ch.junctions = std::make_unique<lsdtt_junction_network_cpu>(*ch.flow, ch.flow->get_sources_index_threshold(2));

    const double a = dx * dx;
    auto make = [&](auto fn) {
        lsdtt_array2d<float> d(3, n, 0.0f);
        lsdtt_array2d<uint8_t> mk(3, n, 1);
        for (int r = 0; r < 3; ++r)
            for (int c = 0; c < n; ++c) d(r, c) = static_cast<float>(fn(r, c));
        return lsdtt_raster_cpu(std::move(d), std::move(mk), m);
    };
    auto grams = [&](int r, int c) {
        if (r != 1) return 0.0;
        return lateral_g_yr + (c == n - 1 ? head_g_yr : 0.0);
    };
    const lsdtt_raster_cpu weight = make([&](int r, int c) { return grams(r, c) / (1000.0 * a); });   // kg m^-2 yr^-1
    const lsdtt_raster_cpu bulk = make([&](int r, int c) { return grams(r, c) / (a * 1.0e4); });      // g cm^-2 yr^-1
    const lsdtt_raster_cpu cr = make([&](int, int) { return conc; });
    const lsdtt_raster_cpu zero = make([&](int, int) { return 0.0; });
    MultiNuclideRasters mc{slot == 0 ? cr : zero, slot == 1 ? cr : zero, slot == 2 ? cr : zero};
    ch.sources = build_network_sources(mc, weight, WeightKind::quartz_kg_m2_yr, bulk);
    ch.area = ch.flow->accumulate();
    ch.length.assign(static_cast<std::size_t>(3 * n), dx);
    return ch;
}

// Pulse / step injector at the head pixel.
class Injector : public StorageModel
{
public:
    Injector(std::int64_t head, bool step, double a) : head_(head), step_(step), a_(a) {}
    bool acts_on_pixels() const override { return true; }
    void exchange_pixel(std::int64_t k, std::int32_t, Flux& f, double t) override
    {
        if (k != head_) return;
        if (step_) { if (t >= 0.0) f.atoms[0] *= (1.0 - a_); }
        else if (t == 0.0) f.atoms[0] += 1.0;
    }
private:
    std::int64_t head_;
    bool step_;
    double a_;
};

// Pizzuto & Huffman eq. 36 series g(s) = sum_{i>=1} s^{i-1} x^i / ((i-1)! i!).
double ph_series(double x, double s)
{
    double term = x, sum = term;   // i = 1
    for (int i = 2; i < 200; ++i)
    {
        term *= s * x / ((i - 1.0) * i);
        sum += term;
        if (term < 1e-18 * sum) break;
    }
    return sum;
}
// Cumulative arrival of a unit pulse at x by time t, and the integral of g.
double ph_int_g(double x, double t, bool weighted)
{
    const int m = 2000;
    const double h = t / m;
    double s = 0.0;
    for (int i = 0; i <= m; ++i)
    {
        const double u = i * h;
        const double w = (i == 0 || i == m) ? 1.0 : (i % 2 ? 4.0 : 2.0);
        s += w * (weighted ? std::exp(-u) : 1.0) * ph_series(x, u);
    }
    return s * h / 3.0;
}
double ph_cdf(double x, double t) { return std::exp(-x) * (1.0 + ph_int_g(x, t, true)); }
double ph_storage(double x, double t) { return std::exp(-x) * std::exp(-t) * (1.0 + ph_int_g(x, t, false)); }

std::array<PathwayProduction, kNuclides> flat_production(int slot, double P, double lambda)
{
    std::array<PathwayProduction, kNuclides> p{};
    for (int c = 0; c < kNuclides; ++c)
    {
        p[c].lambda = (c == slot) ? lambda : 0.0;
        p[c].P[0] = (c == slot) ? P : 0.0;
        for (int i = 0; i < 4; ++i) p[c].Gamma[i] = 1.0e30;   // uniform with depth
    }
    return p;
}

}  // namespace

int main()
{
    try
    {
        // ======================= R1: Lauer & Willenbring =======================
        {
            const double lambda = std::log(2.0) / 5730.0;
            const double C0 = 9.36e4, t_prod = 21800.0, P = C0 / t_prod;
            const double M0 = 2.0e5 * 0.15 * 1.0e6;               // sand load at Smithfield, g/yr
            const double x_lat = 83000.0, Sc = 76000.0;           // channel lengths, m
            WellMixedParams wp;
            wp.form = WellMixedForm::lauer_willenbring;
            wp.width_coefficient = 1500.0; wp.width_exponent = 0.0; wp.valley_to_channel_width_ratio = 1.0;
            wp.storage_depth_coefficient = 5.7; wp.storage_depth_exponent = 0.0;
            wp.fill_density_kg_m3 = 1600.0;
            wp.migration_rate_m_yr = 0.24; wp.sinuosity = 1.8;
            wp.aggradation_rate_m_yr = 0.0006; wp.floodplain_class_fraction = 0.75;
            const double rho = 1.6e6, fs = 0.75, H = 5.7, Bf = 1500.0, c = 0.24, Om = 1.8, sig = 0.0006;
            const double mex = c * H * fs * rho, magg = sig * Bf * fs * rho / Om;   // per channel length
            const double x_ex = M0 / mex, x_agg = M0 / magg;
            const double t_ex = Bf / (c * Om), t_agg = H / sig;
            const double Sig = 1.0 / t_ex + 1.0 / t_agg + lambda;
            const double Ds = lambda / Sig, Ps = (1.0 / t_prod) / Sig, Ls = x_ex / x_lat, Fs = x_ex / x_agg,
                         Ss = x_ex / Sc;
            std::cout << std::setprecision(4) << "R1 groups: L* " << Ls << " P* " << Ps << " D* " << Ds
                      << " F* " << Fs << " S* " << Ss << " (Table 3: 0.22 0.089 0.24 0.37 0.23); t_ex "
                      << t_ex << " t_agg " << t_agg << "\n";
            check(std::fabs(Ls - 0.22) < 0.005 && std::fabs(Ps - 0.089) < 0.0005 && std::fabs(Ds - 0.24) < 0.005
                      && std::fabs(Fs - 0.37) < 0.005,
                  "R1 dimensionless groups match Table 3");
            check(std::fabs(t_ex - 3470.0) < 5.0 && std::fabs(t_agg - 9500.0) < 1.0, "R1 timescales match Table 3");

            auto eq17 = [&](double xh, double L, double F) {
                const double A = (L + Ps) * C0, B = L + Ds, Fe = L - F;
                if (std::fabs(Fe) < 1e-12) return A / B - (A / B - C0) * std::exp(-B / Ss * xh);
                const double K = (A / B - C0) * std::pow(Ss, B / Fe);
                return A / B - K * std::pow(Ss + Fe * xh, -B / Fe);
            };
            auto run = [&](int n, double lat_per_m, double sigma, double prodP, std::vector<double>& out,
                           double& budget_err) {
                const double dxv = Sc / (Om * n);   // valley length per pixel
                Chain ch = make_chain(n, dxv, M0, lat_per_m * dxv * Om, 2, C0);
                WellMixedParams q = wp;
                q.aggradation_rate_m_yr = sigma;
                StorageNetwork net(*ch.flow, *ch.junctions, ch.sources);
                WellMixedModel m(net, ch.sources, ch.area, ch.length, {flat_production(2, prodP, lambda)}, q);
                m.initialise_at_instantaneous(net);
                for (int y = 0; y < 30000; ++y) net.run_year(y, &m);   // slowest mode ~ 1/lambda = 8.3 kyr
                out.assign(static_cast<std::size_t>(n) + 1, C0);
                for (int j = 1; j <= n; ++j) out[j] = net.last_flux(ch.pixel(j)).concentration(2);
                const double outflow = net.last_flux(ch.pixel(n)).weight * ch.sources.weight_to_grams;
                const double supply = M0 + n * lat_per_m * dxv * Om;
                const double agg = n * sig * Bf * fs * rho * dxv * (sigma > 0.0 ? 1.0 : 0.0);
                budget_err = std::fabs(outflow - (supply - agg)) / supply;
                check(m.totals().n_depleted == 0, "R1 channel never depleted");
            };
            auto worst = [&](const std::vector<double>& num, int n, auto exact) {
                double w = 0.0;
                for (int j = 1; j <= n; ++j) w = std::max(w, std::fabs(num[j] / exact(double(j) / n) - 1.0));
                return w;
            };
            std::vector<double> a, b;
            double be;
            const double mlat = M0 / x_lat;
            run(760, mlat, sig, P, a, be);
            const double e760 = worst(a, 760, [&](double xh) { return eq17(xh, Ls, Fs); });
            check(be < 1e-5, "R1 sand budget: outflow = supply - aggradation");
            run(1520, mlat, sig, P, b, be);
            const double e1520 = worst(b, 1520, [&](double xh) { return eq17(xh, Ls, Fs); });
            std::cout << "R1 eq. 17: worst rel error " << e760 << " (760 px), " << e1520
                      << " (1520 px); outlet C/C0 " << a[760] / C0 << " (eq. 17 " << eq17(1.0, Ls, Fs) / C0 << ")\n";
            check(e760 < 3e-3, "R1 eq. 17 profile reproduced (760 px)");
            check(e1520 < 0.6 * e760, "R1 eq. 17 error falls with resolution");
            check(a[760] / C0 > 0.65 && a[760] / C0 < 0.75, "R1 Fig. 5b: about 30 % loss through the reach");

            // Eq. 20: no tributaries, no aggradation.
            const double Sig0 = 1.0 / t_ex + lambda, D0 = lambda / Sig0, R = C0 / (lambda * t_prod);
            auto eq20 = [&](double xh, double Rs) { return Rs + (C0 - Rs) * std::exp(-D0 / Ss * xh); };
            run(760, 0.0, 0.0, P, a, be);
            const double e20 = worst(a, 760, [&](double xh) { return eq20(xh, R); });
            run(760, 0.0, 0.0, 0.0, b, be);
            const double e20d = worst(b, 760, [&](double xh) { return eq20(xh, 0.0); });
            std::cout << "R1 eq. 20: worst rel error " << e20 << " (production), " << e20d << " (R* = 0); outlet "
                      << a[760] / C0 << " / " << b[760] / C0 << "\n";
            check(e20 < 3e-3 && e20d < 3e-3, "R1 eq. 20 profiles reproduced");
        }

        // ======================= R2: Pizzuto & Huffman =========================
        {
            const double Ls = 50000.0, TR = 1000.0, dx = 50.0;
            const int n = 3000;
            WellMixedParams wp;
            wp.form = WellMixedForm::lauer_willenbring;
            wp.width_coefficient = TR * 1.0; wp.width_exponent = 0.0; wp.valley_to_channel_width_ratio = 1.0;
            wp.storage_depth_coefficient = 1.0; wp.storage_depth_exponent = 0.0;
            wp.fill_density_kg_m3 = 1600.0;
            wp.migration_rate_m_yr = 1.0; wp.sinuosity = 1.0;
            wp.aggradation_rate_m_yr = 0.0; wp.floodplain_class_fraction = 1.0;
            const double W = 1.6e6 * Ls;   // load so that L_s = W / (c H rho)
            const std::vector<double> xs{0.5, 1.0, 2.0, 3.0};
            const std::vector<double> ts{0.5, 1.0, 2.0, 4.0, 6.0};

            for (bool step : {false, true})
            {
                Chain ch = make_chain(n, dx, W, 0.0, 0, step ? 1.0 : 0.0);
                StorageNetwork net(*ch.flow, *ch.junctions, ch.sources);
                WellMixedModel m(net, ch.sources, ch.area, ch.length, {flat_production(0, 0.0, 0.0)}, wp);
                m.initialise_at_instantaneous(net);
                Injector inj(ch.pixel(1), step, 0.7);
                CompositeStorageModel both({&inj, &m});
                std::vector<double> cum(xs.size(), 0.0);
                double worst_cdf = 0.0, worst_store = 0.0, worst_step = 0.0;
                const int years = static_cast<int>(ts.back() * TR);
                std::size_t next = 0;
                for (int y = 0; y < years; ++y)
                {
                    net.run_year(y, &both);
                    for (std::size_t i = 0; i < xs.size(); ++i)
                    {
                        const int j = static_cast<int>(std::lround(xs[i] * Ls / dx));
                        cum[i] += net.last_flux(ch.pixel(j)).atoms[0];
                    }
                    if (next < ts.size() && y + 1 == static_cast<int>(ts[next] * TR))
                    {
                        const double t = ts[next];
                        for (std::size_t i = 0; i < xs.size(); ++i)
                        {
                            const int j = static_cast<int>(std::lround(xs[i] * Ls / dx));
                            if (!step)
                            {
                                worst_cdf = std::max(worst_cdf, std::fabs(cum[i] - ph_cdf(xs[i], t)));
                                const double xm = (j - 0.5) * dx / Ls;
                                const double st = m.store(ch.pixel(j)).atoms[0] / (dx / Ls);
                                worst_store = std::max(worst_store, std::fabs(st / ph_storage(xm, t) - 1.0));
                            }
                            else
                            {
                                const double Cn = net.last_flux(ch.pixel(j)).concentration(0);
                                const double Ca = 1.0 - 0.7 * ph_cdf(xs[i], t - 0.5 / TR);
                                worst_step = std::max(worst_step, std::fabs(Cn - Ca));
                            }
                        }
                        ++next;
                    }
                }
                if (!step)
                {
                    std::cout << "R2 pulse: worst |cumulative arrival - eq. 36| " << worst_cdf
                              << "; worst rel storage error vs eq. 37 " << worst_store << "\n";
                    check(worst_cdf < 5e-3, "R2 eq. 36 pulse arrival reproduced");
                    check(worst_store < 1e-2, "R2 eq. 37 storage reproduced");
                }
                else
                {
                    std::cout << "R2 step: worst |C - eq. 38| " << worst_step << "\n";
                    check(worst_step < 5e-3, "R2 eq. 38 step reproduced");
                }
            }
        }

        // ======================= Y: Yanites bucket ============================
        {
            auto tc = cosmo_storage_test::build(false);
            StorageNetwork net(*tc.flow, *tc.junctions, tc.sources);
            WellMixedParams wp;
            wp.form = WellMixedForm::yanites_bucket;
            wp.storage_depth_coefficient = 2.0e-4; wp.storage_depth_exponent = 0.5;   // Yanites Table 1
            const auto prod = flat_production(0, 5.0, 0.0);
            WellMixedModel m(net, tc.sources, tc.drainage_area_m2, tc.flow_length_m, {prod}, wp);
            const std::int32_t l = net.links().front();
            double V = 0.0;
            for (std::int64_t k : net.link_pixels(l))
            {
                const double A = tc.drainage_area_m2[k];
                V += 10.0 * 1.1265e-3 * std::pow(A, 0.4466) * 2.0e-4 * std::sqrt(A) * tc.flow_length_m[k] * 1.8e6;
            }
            check(close_rel(m.bucket_mass_g(l), V, 1e-12), "Y link store mass = sum w h l rho");
            m.initialise_at_instantaneous(net);
            for (int y = 0; y < 20000; ++y) net.run_year(y, &m);
            double gained = 0.0, stored_q = 0.0;
            for (std::int64_t k : net.channel_order())
                if (net.receiver(k) < 0) gained += net.last_flux(k).atoms[0] - net.instantaneous()[k].atoms[0];
            for (std::int32_t li : net.links()) stored_q += m.store(li).weight * m.store_production(li, 0);
            std::cout << "Y: network transit gain " << gained << ", sum P x stored quartz " << stored_q << "\n";
            check(close_rel(gained, stored_q, 1e-9), "Y Yanites eq. 29 (Little's law) on the network");
        }

        // ======================= N =================================================
        {
            auto tc = cosmo_storage_test::build(false);
            StorageNetwork net(*tc.flow, *tc.junctions, tc.sources);
            auto refused = [&](WellMixedParams q) {
                try { WellMixedModel m(net, tc.sources, tc.drainage_area_m2, tc.flow_length_m, {flat_production(0, 1, 0)}, q); }
                catch (const std::invalid_argument&) { return true; }
                return false;
            };
            WellMixedParams q; q.sinuosity = 0.9;
            check(refused(q), "N sinuosity below 1 refused");
            q = {}; q.floodplain_class_fraction = 0.0;
            check(refused(q), "N zero floodplain fraction refused");
            q = {}; q.aggradation_rate_m_yr = -1.0;
            check(refused(q), "N negative aggradation refused");
        }
    }
    catch (const std::exception& e)
    {
        std::cerr << "FAIL: unexpected exception: " << e.what() << "\n";
        return 1;
    }
    std::cout << g_checks << " checks, " << g_failures << " failures\n";
    return g_failures == 0 ? 0 : 1;
}
