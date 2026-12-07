// lsdtt_cosmo_storage_network_cpu.hpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// -----------------------------------------------------------------------------
// Network engine of the cosmogenic sand-storage tracer.
//
// SOURCES are the rasters lsdtt-cosmo-prediction writes: per-pixel Be-10,
// Al-26 and C-14 concentrations and the accumulation weight (the effective
// erosion rate, or the quartz weight when quartz fertility or ice is on). A
// pixel takes part only where all four are valid, exactly as in
// calculate_accumulated_crn_raster_multi.
//
// ROUTING. Hillslope pixels never change, so their fluxes are summed once into
// the channel pixel each drains to (its "lateral" input). Each model year then
// walks the channel pixels in topological order (upstream first): the flux
// leaving a channel pixel is its lateral input plus what its channel donors
// pass on, after the storage model has exchanged material with it. Storage
// models act at the downstream-most pixel of each link (a link is the channel
// between two junctions, identified by its upstream junction).
//
// INSTANTANEOUS RUN. With no storage model the flux is the forward-push
// accumulation of calculate_accumulated_crn_raster_multi, done with the same
// products (double(conc) * double(weight)) in the same order. The
// accumulated concentration is atoms / weight.
//
// A Flux carries, per year:
//   bulk     g of sediment (from the erosion rate and the cell area)
//   weight   the accumulation weight, summed as the kernel sums it
//   atoms[n] weight * concentration, summed (so atoms / weight = concentration)
// The quartz share of the bulk, needed to turn a deposit's bulk thickness into
// carried atoms, is weight_to_grams * weight / bulk.
// -----------------------------------------------------------------------------

#ifndef LSDTT_COSMO_STORAGE_NETWORK_CPU_HPP
#define LSDTT_COSMO_STORAGE_NETWORK_CPU_HPP

#include <array>
#include <cstdint>
#include <vector>

#include "lsdtt_cosmo_raster_cpu.hpp"
#include "lsdtt_cosmo_storage_stratigraphy_cpu.hpp"

namespace lsdtt
{

class lsdtt_flowinfo;
class lsdtt_junction_network_cpu;

namespace cosmo_storage
{

struct Flux
{
    double bulk = 0.0;
    double weight = 0.0;
    std::array<double, kNuclides> atoms{{0.0, 0.0, 0.0}};
    double stored = 0.0;   // g of the bulk that has been through storage

    Flux& operator+=(const Flux& o)
    {
        bulk += o.bulk; weight += o.weight; stored += o.stored;
        for (int n = 0; n < kNuclides; ++n) atoms[n] += o.atoms[n];
        return *this;
    }
    // Keep a fraction s of every component (0 <= s <= 1).
    void scale(double s)
    {
        bulk *= s; weight *= s; stored *= s;
        for (int n = 0; n < kNuclides; ++n) atoms[n] *= s;
    }
    double concentration(int n) const { return atoms[n] / weight; }
};

enum class WeightKind
{
    erosion_eff,        // weight raster = effective erosion rate, g cm^-2 yr^-1
    quartz_kg_m2_yr     // weight raster = quartz delivered, kg m^-2 yr^-1
};

struct NetworkSources
{
    std::vector<Flux> pixel;        // per pixel (row-major); zero where invalid
    std::vector<std::uint8_t> valid;
    double weight_to_grams = 0.0;   // grams per unit of weight, per pixel per year
    double cell_area_m2 = 0.0;
};

// Builds per-pixel source fluxes. bulk_eff_erate is the effective erosion rate
// raster (g cm^-2 yr^-1) used for the bulk sediment mass; it may be the same
// raster as `weight` (kind erosion_eff).
//
// window_fraction (optional): per pixel, the fraction of that source's quartz
// supply that falls in the sample's sieve window. The mixing weight is then
// weight x window_fraction, so a sample is the mean over quartz IN THE WINDOW
// (bulk mass is unchanged). A pixel where it is nodata is not a source. With
// no raster, or a fraction of exactly 1, the sources are unchanged bit for bit.
NetworkSources build_network_sources(const MultiNuclideRasters& conc,
                                     const lsdtt_raster_cpu& weight,
                                     WeightKind kind,
                                     const lsdtt_raster_cpu& bulk_eff_erate,
                                     const lsdtt_raster_cpu* window_fraction = nullptr);

// A storage model exchanges material with the flux at channel pixels (if
// acts_on_pixels()) and with the flux leaving each link.
class StorageModel
{
public:
    virtual ~StorageModel() = default;
    virtual void begin_year(double /*t*/) {}
    // f is the flux leaving the channel pixel `flat` (of link `link`) this
    // year, before any link exchange. Called only if acts_on_pixels().
    virtual bool acts_on_pixels() const { return false; }
    virtual void exchange_pixel(std::int64_t /*flat*/, std::int32_t /*link*/, Flux& /*f*/,
                                double /*t*/) {}
    // f is the flux leaving the link's downstream-most pixel this year; the
    // model may take material out of it (deposition) or add to it (release).
    virtual void exchange(std::int32_t /*link*/, Flux& /*f*/, double /*t*/) {}
    virtual void end_year(double /*t*/) {}
};

// Several models acting together, in order (for example the active layer,
// then valley-floor storage).
class CompositeStorageModel : public StorageModel
{
public:
    explicit CompositeStorageModel(std::vector<StorageModel*> models) : models_(std::move(models)) {}
    void begin_year(double t) override { for (auto* m : models_) m->begin_year(t); }
    bool acts_on_pixels() const override
    {
        for (auto* m : models_) if (m->acts_on_pixels()) return true;
        return false;
    }
    void exchange_pixel(std::int64_t flat, std::int32_t link, Flux& f, double t) override
    {
        for (auto* m : models_) if (m->acts_on_pixels()) m->exchange_pixel(flat, link, f, t);
    }
    void exchange(std::int32_t link, Flux& f, double t) override
    {
        for (auto* m : models_) m->exchange(link, f, t);
    }
    void end_year(double t) override { for (auto* m : models_) m->end_year(t); }
private:
    std::vector<StorageModel*> models_;
};

class StorageNetwork
{
public:
    StorageNetwork(const lsdtt_flowinfo& flow,
                   const lsdtt_junction_network_cpu& junctions,
                   const NetworkSources& sources);

    // One model year. model may be null (instantaneous routing).
    void run_year(double t, StorageModel* model);

    // Start / stop adding annual fluxes into the reported mean.
    void reset_report();
    int report_years() const { return report_years_; }

    // Flux leaving pixel `flat` in the last year (channel pixels), or the
    // static accumulated flux (hillslope pixels).
    const Flux& last_flux(std::int64_t flat) const { return last_[flat]; }

    // Mean concentration over the reported years at every pixel: atoms / weight
    // of the summed fluxes. NaN where the pixel carries no weight.
    std::vector<double> reported_concentration(int nuclide) const;
    std::vector<double> reported_bulk_per_year() const;
    // Share of the reported bulk flux that has been through storage.
    std::vector<double> reported_stored_fraction() const;

    // Network description.
    const std::vector<std::int64_t>& channel_order() const { return channel_order_; }
    std::int32_t link_of(std::int64_t flat) const { return link_of_[flat]; }
    bool is_link_outlet(std::int64_t flat) const { return link_outlet_[flat] != 0; }
    // Channel receiver of a channel pixel, -1 at a network outlet.
    std::int64_t receiver(std::int64_t flat) const { return receiver_[flat]; }
    const std::vector<std::int32_t>& links() const { return links_; }
    // Channel pixels of a link, upstream first.
    const std::vector<std::int64_t>& link_pixels(std::int32_t link) const;
    // Long-term mean flux entering the network at a channel pixel from its
    // hillslopes and itself (no channel inflow).
    const Flux& lateral(std::int64_t flat) const { return lateral_[flat]; }

    // Instantaneous accumulated flux at every pixel (the no-storage answer).
    const std::vector<Flux>& instantaneous() const { return instantaneous_; }

    std::int64_t n_pixels() const { return static_cast<std::int64_t>(last_.size()); }

private:
    std::vector<std::int64_t> channel_order_;
    std::vector<std::int64_t> receiver_;       // -1 if none
    std::vector<std::uint8_t> is_channel_;
    std::vector<std::int32_t> link_of_;
    std::vector<std::uint8_t> link_outlet_;
    std::vector<std::int32_t> links_;
    std::vector<std::vector<std::int64_t>> link_pixels_;   // indexed by link id
    std::vector<Flux> lateral_;
    std::vector<Flux> instantaneous_;
    std::vector<Flux> last_;
    std::vector<Flux> work_;
    std::vector<Flux> sum_;
    int report_years_ = 0;
};

}  // namespace cosmo_storage
}  // namespace lsdtt

#endif  // LSDTT_COSMO_STORAGE_NETWORK_CPU_HPP
