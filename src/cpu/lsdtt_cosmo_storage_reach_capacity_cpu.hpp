// lsdtt_cosmo_storage_reach_capacity_cpu.hpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// -----------------------------------------------------------------------------
// reach_capacity: event storage in the valley floor of each link.
//
// GEOMETRY. Channel width W_c = k A^b (A drainage area, m^2). The valley floor
// is valley_to_channel_width_ratio * W_c wide, so a link's floor area is the
// sum over its pixels of that width times the pixel's flow length (cell size,
// or its diagonal). Capacity = floor area * max_storage_thickness.
//
// EVENTS, per link and per year, from the link's own random stream (so the
// events do not depend on the order links are visited):
//   * deposition, Poisson with mean interval mean_deposition_interval_yr: a
//     deposit of thickness d ~ U(0, max_storage_thickness), capped at the free
//     space, laid over the whole floor. Its mass M = floor area * d *
//     fill_density is taken from the flux leaving the link. When M exceeds
//     that year's flux the rest is EXTRA EVENT SUPPLY: it is created with the
//     flux's composition and recorded as a debt, repaid by withholding
//     withhold_fraction of the link's outflow in later years. The long-term
//     supply therefore still equals the erosion budget.
//   * removal, Poisson with mean interval mean_deposition_interval_yr /
//     removal_multiplier: a depth ~ U(0, stack thickness) taken from the top,
//     most recent first, possibly through several deposits.
//
// EQUILIBRIUM. Every controller_window_yr the removal multiplier is adjusted
// so that the network's total stored mass moves towards target_fill_fraction
// of the total capacity. Links still gain and lose individually. In relaxed
// mode the target drifts by target_fill_drift_per_kyr after spin-up.
//
// ATOMS. Each link holds a StratigraphicStack with two classes: quartz (which
// carries the counted atoms, per gram of quartz) and the rest. Production in
// storage uses the link's own surface production (its elevation, latitude and
// shielding), supplied by the caller.
// -----------------------------------------------------------------------------

#ifndef LSDTT_COSMO_STORAGE_REACH_CAPACITY_CPU_HPP
#define LSDTT_COSMO_STORAGE_REACH_CAPACITY_CPU_HPP

#include <array>
#include <cstdint>
#include <memory>
#include <random>
#include <vector>

#include "lsdtt_cosmo_storage_network_cpu.hpp"
#include "lsdtt_cosmo_storage_stratigraphy_cpu.hpp"

namespace lsdtt
{
namespace cosmo_storage
{

struct ReachCapacityParams
{
    double width_coefficient = 1.1265e-3;        // m, with A in m^2
    double width_exponent = 0.4466;
    double valley_to_channel_width_ratio = 10.0;
    double max_storage_thickness_m = 2.0;
    double fill_density_kg_m3 = 1800.0;
    double mean_deposition_interval_yr = 500.0;
    double target_fill_fraction = 0.5;
    double target_fill_drift_per_kyr = 0.0;      // relaxed mode (after spin-up)
    double withhold_fraction = 0.5;
    double controller_window_yr = 200.0;
    std::uint64_t seed = 1;
};

struct ReachCapacityTotals
{
    double deposited_g = 0.0, released_g = 0.0;
    double borrowed_g = 0.0, withheld_g = 0.0;
    long n_deposits = 0, n_removals = 0;
};

class ReachCapacityModel : public StorageModel
{
public:
    // link_production[l]: surface production at link l (indexed by link id;
    // only links in net.links() are used). drainage_area_m2: per pixel.
    // flow_length_m: per pixel, the distance to its receiver.
    ReachCapacityModel(const StorageNetwork& net,
                       const NetworkSources& sources,
                       const std::vector<double>& drainage_area_m2,
                       const std::vector<double>& flow_length_m,
                       const std::vector<std::array<PathwayProduction, kNuclides>>& link_production,
                       const ReachCapacityParams& params);

    void begin_year(double t) override;
    void exchange(std::int32_t link, Flux& f, double t) override;
    void end_year(double t) override;

    // Start the relaxed drift (call at the end of spin-up).
    void start_relaxed(double t) { relaxed_start_ = t; }

    double channel_width_m(double area_m2) const;
    double floor_area_m2(std::int32_t link) const { return floor_area_[link]; }
    double capacity_g(std::int32_t link) const;
    double stored_g(std::int32_t link) const;
    double total_capacity_g() const { return total_capacity_g_; }
    double total_stored_g() const;
    double removal_multiplier() const { return removal_multiplier_; }
    double target_fill_fraction(double t) const;
    const ReachCapacityTotals& totals() const { return totals_; }
    void reset_totals() { totals_ = {}; residence_.clear(); }
    // (mass g, time stored yr) of every piece released since reset_totals().
    const std::vector<std::pair<double, double>>& residence() const { return residence_; }
    const StratigraphicStack& stack(std::int32_t link) const { return *stacks_[link]; }

private:
    double g_cm2_from_m(double m) const { return m * params_.fill_density_kg_m3 / 10.0; }

    ReachCapacityParams params_;
    double weight_to_grams_;
    std::vector<double> floor_area_;                       // m^2, by link id
    std::vector<std::unique_ptr<StratigraphicStack>> stacks_;
    std::vector<std::mt19937_64> rng_;
    std::vector<double> debt_g_;
    std::vector<std::int32_t> links_;
    double total_capacity_g_ = 0.0;
    double removal_multiplier_ = 1.0;
    double window_start_ = 0.0;
    double relaxed_start_ = -1.0;
    ReachCapacityTotals totals_;
    std::vector<std::pair<double, double>> residence_;
};

}  // namespace cosmo_storage
}  // namespace lsdtt

#endif  // LSDTT_COSMO_STORAGE_REACH_CAPACITY_CPU_HPP
