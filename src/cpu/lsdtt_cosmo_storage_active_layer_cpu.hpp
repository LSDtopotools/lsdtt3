// lsdtt_cosmo_storage_active_layer_cpu.hpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// -----------------------------------------------------------------------------
// Active layer of the cosmogenic sand-storage tracer: the bed material in
// transit, and the basis of the active-bed REFERENCE run.
//
// Each channel pixel's active bed is a well-mixed linear reservoir. Grains
// move at a virtual velocity v (a long-term mean of hop length over rest time,
// as in Yanites et al. 2009, eq. 6, and Benda & Dunne 1997), so the mean time
// spent in a pixel is tau = flow length / v and the reservoir releases its
// contents at rate 1 / tau. The stored mass is therefore the throughput times
// tau; it is not set from a channel width and layer thickness.
//
// Production in the layer is the depth average over the active-layer
// thickness h_a, below a water-shielding depth D_w (user fraction of bankfull
// depth, default 0: bed exposed at low flow, the upper bound):
//     P_a = sum_i P_i Gamma_i / h_a (e^{-D_w/Gamma_i} - e^{-(D_w + h_a)/Gamma_i})
//
// EXACT ANNUAL UPDATE. With inflow I (constant through the year), every
// conserved quantity x (bulk, weight, stored tag) follows dx/dt = I - x/tau,
// and the atoms follow dA/dt = I_A - (1/tau + lambda) A + P_a W(t), where W is
// the weight (quartz) in the layer. Both are integrated in closed form over
// the year; the outflow is the time integral of x / tau. Mass is conserved
// exactly: outflow = inflow + start - end.
//
// Units follow Flux: atoms are carried as concentration x weight, so
// production adds P_a x weight per year.
// -----------------------------------------------------------------------------

#ifndef LSDTT_COSMO_STORAGE_ACTIVE_LAYER_CPU_HPP
#define LSDTT_COSMO_STORAGE_ACTIVE_LAYER_CPU_HPP

#include <array>
#include <cstdint>
#include <vector>

#include "lsdtt_cosmo_storage_network_cpu.hpp"

namespace lsdtt
{
namespace cosmo_storage
{

struct ActiveLayerParams
{
    // Virtual velocity of the bed material (m/yr). 130 m/yr is Benda & Dunne's
    // long-term value for their gravel-dominated bed; sand moves faster and
    // still needs a literature source, so this is swept.
    double virtual_velocity_m_yr = 130.0;
    double thickness_m = 0.5;            // Benda & Dunne's active layer
    double fill_density_kg_m3 = 1800.0;
    double water_depth_m = 0.0;          // water shielding above the bed
};

// Depth-averaged production in a layer of mass thickness h below mass depth d
// (both g cm^-2), per pathway summed.
double layer_average_production(const PathwayProduction& p, double d, double h);

// One year of a linear reservoir: `stock` holds the reservoir contents (in
// Flux units) at the start of the year and is updated to the end; returns the
// outflow over the year. production[n] = P_a for nuclide n (atoms g^-1 yr^-1).
Flux linear_reservoir_year(Flux& stock, const Flux& inflow, double tau_yr,
                           const std::array<double, kNuclides>& lambda,
                           const std::array<double, kNuclides>& production);

class ActiveLayerModel : public StorageModel
{
public:
    // flow_length_m: per pixel; link_production indexed by link id (or one
    // entry used everywhere).
    ActiveLayerModel(const StorageNetwork& net,
                     const std::vector<double>& flow_length_m,
                     const std::vector<std::array<PathwayProduction, kNuclides>>& link_production,
                     const ActiveLayerParams& params);

    bool acts_on_pixels() const override { return true; }
    void exchange_pixel(std::int64_t flat, std::int32_t link, Flux& f, double t) override;

    // Start every pixel at the steady state of its instantaneous inflow
    // (shortens spin-up; the instantaneous fluxes have no production in transit).
    void initialise_at_instantaneous(const StorageNetwork& net);

    double tau_yr(std::int64_t flat) const { return tau_[flat]; }
    const Flux& stock(std::int64_t flat) const { return stock_[flat]; }
    double production(std::int32_t link, int n) const { return pa_[link][n]; }

private:
    ActiveLayerParams params_;
    std::vector<double> tau_;
    std::vector<Flux> stock_;
    std::vector<std::array<double, kNuclides>> pa_;     // by link id
    std::array<double, kNuclides> lambda_{};
};

}  // namespace cosmo_storage
}  // namespace lsdtt

#endif  // LSDTT_COSMO_STORAGE_ACTIVE_LAYER_CPU_HPP
