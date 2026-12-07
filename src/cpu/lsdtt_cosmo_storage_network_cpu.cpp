// lsdtt_cosmo_storage_network_cpu.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// See the header.

#include "lsdtt_cosmo_storage_network_cpu.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "lsdtt_flowinfo_cpu.hpp"
#include "lsdtt_junction_network_cpu.hpp"

namespace lsdtt
{
namespace cosmo_storage
{

NetworkSources build_network_sources(const MultiNuclideRasters& conc,
                                     const lsdtt_raster_cpu& weight,
                                     WeightKind kind,
                                     const lsdtt_raster_cpu& bulk_eff_erate,
                                     const lsdtt_raster_cpu* window_fraction)
{
    const lsdtt_raster_meta& meta = conc.Be10.get_meta();
    auto same_grid = [&](const lsdtt_raster_meta& m, const char* what)
    {
        if (m.n_rows != meta.n_rows || m.n_cols != meta.n_cols)
            throw std::invalid_argument(std::string("build_network_sources: ") + what
                                        + " does not match the Be10 grid");
    };
    same_grid(conc.Al26.get_meta(), "Al26 raster");
    same_grid(conc.C14.get_meta(), "C14 raster");
    same_grid(weight.get_meta(), "weight raster");
    same_grid(bulk_eff_erate.get_meta(), "erosion-rate raster");
    if (window_fraction) same_grid(window_fraction->get_meta(), "sieve-window fraction raster");

    const int nr = meta.n_rows, nc = meta.n_cols;
    const std::int64_t n = static_cast<std::int64_t>(nr) * nc;
    const double area_m2 = meta.cell_size * meta.cell_size;
    const double area_cm2 = area_m2 * 1.0e4;

    NetworkSources s;
    s.pixel.assign(static_cast<std::size_t>(n), Flux{});
    s.valid.assign(static_cast<std::size_t>(n), 0);
    s.cell_area_m2 = area_m2;
    s.weight_to_grams = (kind == WeightKind::erosion_eff) ? area_cm2 : area_m2 * 1000.0;

    const auto& b = conc.Be10.get_data_array();  const auto& bm = conc.Be10.get_mask_array();
    const auto& a = conc.Al26.get_data_array();  const auto& am = conc.Al26.get_mask_array();
    const auto& c = conc.C14.get_data_array();   const auto& cm = conc.C14.get_mask_array();
    const auto& w = weight.get_data_array();     const auto& wm = weight.get_mask_array();
    const auto& e = bulk_eff_erate.get_data_array();
    const auto& em = bulk_eff_erate.get_mask_array();

    for (std::int64_t k = 0; k < n; ++k)
    {
        const int row = static_cast<int>(k / nc), col = static_cast<int>(k % nc);
        // Same validity rule as calculate_accumulated_crn_raster_multi.
        if (!bm(row, col) || !am(row, col) || !cm(row, col) || !wm(row, col)) continue;
        double wv = static_cast<double>(w(row, col));
        if (window_fraction)
        {
            if (!window_fraction->get_mask_array()(row, col)) continue;
            const double fr = static_cast<double>(window_fraction->get_data_array()(row, col));
            if (!(fr >= 0.0 && fr <= 1.0))
                throw std::invalid_argument("build_network_sources: sieve-window fraction outside [0, 1]");
            wv *= fr;
        }
        Flux& f = s.pixel[static_cast<std::size_t>(k)];
        f.weight = wv;
        f.atoms[0] = static_cast<double>(b(row, col)) * wv;
        f.atoms[1] = static_cast<double>(a(row, col)) * wv;
        f.atoms[2] = static_cast<double>(c(row, col)) * wv;
        f.bulk = em(row, col) ? static_cast<double>(e(row, col)) * area_cm2 : 0.0;
        s.valid[static_cast<std::size_t>(k)] = 1;
    }
    return s;
}

StorageNetwork::StorageNetwork(const lsdtt_flowinfo& flow,
                               const lsdtt_junction_network_cpu& junctions,
                               const NetworkSources& sources)
{
    if (!flow.has_topological_order())
        throw std::invalid_argument("StorageNetwork: flow routing needs build_topological_order");
    const std::int64_t n = static_cast<std::int64_t>(sources.pixel.size());
    if (n != static_cast<std::int64_t>(flow.n_rows()) * flow.n_cols())
        throw std::invalid_argument("StorageNetwork: sources and flow routing differ in size");

    receiver_.assign(static_cast<std::size_t>(n), -1);
    is_channel_.assign(static_cast<std::size_t>(n), 0);
    for (std::int64_t k = 0; k < n; ++k)
    {
        if (!flow.is_valid_cell(k)) continue;
        const std::int64_t r = flow.receiver_of_unchecked(k);
        receiver_[k] = r >= 0 ? r : -1;
        is_channel_[k] = junctions.is_channel(k) ? 1 : 0;
    }

    const std::vector<std::int64_t>& topo = flow.topological_order();

    // Instantaneous accumulation: the kernel's forward push, same order.
    instantaneous_ = sources.pixel;
    for (std::int64_t k : topo)
        if (receiver_[k] >= 0) instantaneous_[receiver_[k]] += instantaneous_[k];

    // Lateral inputs: hillslope pixels summed into the channel pixel they reach.
    lateral_ = sources.pixel;
    for (std::int64_t k : topo)
        if (!is_channel_[k] && receiver_[k] >= 0) lateral_[receiver_[k]] += lateral_[k];

    // Channel pixels in topological order and their links.
    const auto& jid = junctions.junction_id_of_flat_array();
    link_of_.assign(static_cast<std::size_t>(n), -1);
    for (std::int64_t k : topo)
    {
        if (!is_channel_[k]) continue;
        channel_order_.push_back(k);
        const std::int32_t j = jid.data()[k];
        if (j >= 0) link_of_[k] = j;
        if (link_of_[k] < 0)
            throw std::runtime_error("StorageNetwork: channel pixel with no upstream junction");
        const std::int64_t r = receiver_[k];
        if (r >= 0 && is_channel_[r] && jid.data()[r] < 0) link_of_[r] = link_of_[k];
    }
    link_outlet_.assign(static_cast<std::size_t>(n), 0);
    std::int32_t max_link = -1;
    for (std::int64_t k : channel_order_)
    {
        const std::int64_t r = receiver_[k];
        link_outlet_[k] = (r < 0 || !is_channel_[r] || link_of_[r] != link_of_[k]) ? 1 : 0;
        max_link = std::max(max_link, link_of_[k]);
    }
    link_pixels_.assign(static_cast<std::size_t>(max_link + 1), {});
    for (std::int64_t k : channel_order_) link_pixels_[link_of_[k]].push_back(k);
    for (std::int32_t l = 0; l <= max_link; ++l)
        if (!link_pixels_[l].empty()) links_.push_back(l);

    last_ = instantaneous_;
    work_.assign(static_cast<std::size_t>(n), Flux{});
    sum_.assign(static_cast<std::size_t>(n), Flux{});
}

const std::vector<std::int64_t>& StorageNetwork::link_pixels(std::int32_t link) const
{
    return link_pixels_.at(static_cast<std::size_t>(link));
}

void StorageNetwork::run_year(double t, StorageModel* model)
{
    if (model) model->begin_year(t);
    const bool pixels = model && model->acts_on_pixels();
    for (std::int64_t k : channel_order_) work_[k] = lateral_[k];
    for (std::int64_t k : channel_order_)
    {
        Flux f = work_[k];
        if (pixels) model->exchange_pixel(k, link_of_[k], f, t);
        if (model && link_outlet_[k]) model->exchange(link_of_[k], f, t);
        last_[k] = f;
        sum_[k] += f;
        const std::int64_t r = receiver_[k];
        if (r >= 0 && is_channel_[r]) work_[r] += f;
    }
    ++report_years_;
    if (model) model->end_year(t);
}

void StorageNetwork::reset_report()
{
    for (std::int64_t k : channel_order_) sum_[k] = Flux{};
    report_years_ = 0;
}

std::vector<double> StorageNetwork::reported_concentration(int nuclide) const
{
    const double nan = std::numeric_limits<double>::quiet_NaN();
    std::vector<double> out(last_.size(), nan);
    for (std::size_t k = 0; k < out.size(); ++k)
    {
        const Flux& f = (is_channel_[k] && report_years_ > 0) ? sum_[k] : instantaneous_[k];
        if (f.weight > 0.0) out[k] = f.atoms[nuclide] / f.weight;
    }
    return out;
}

std::vector<double> StorageNetwork::reported_bulk_per_year() const
{
    std::vector<double> out(last_.size(), 0.0);
    for (std::size_t k = 0; k < out.size(); ++k)
        out[k] = (is_channel_[k] && report_years_ > 0) ? sum_[k].bulk / report_years_
                                                       : instantaneous_[k].bulk;
    return out;
}

std::vector<double> StorageNetwork::reported_stored_fraction() const
{
    std::vector<double> out(last_.size(), 0.0);
    for (std::size_t k = 0; k < out.size(); ++k)
        if (is_channel_[k] && report_years_ > 0 && sum_[k].bulk > 0.0)
            out[k] = sum_[k].stored / sum_[k].bulk;
    return out;
}

}  // namespace cosmo_storage
}  // namespace lsdtt
