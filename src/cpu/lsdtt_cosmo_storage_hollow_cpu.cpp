// lsdtt_cosmo_storage_hollow_cpu.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// See the header.

#include "lsdtt_cosmo_storage_hollow_cpu.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

#include "../core/lsdtt_flow_base.hpp"
#include "lsdtt_cosmo_storage_network_cpu.hpp"
#include "lsdtt_raster_cpu.hpp"

namespace lsdtt
{
namespace cosmo_storage
{

namespace
{

bool positive_finite(double v) { return std::isfinite(v) && v > 0.0; }

}  // namespace

HollowSet place_hollows(const lsdtt_flow_base& flow,
                        const StorageNetwork& net,
                        const lsdtt_raster_cpu* gradient,
                        const HollowPlacementParams& p)
{
    if (!flow.has_s_vector())
        throw std::invalid_argument("place_hollows: the flow needs its s_vector");
    const lsdtt_raster_meta& m = flow.meta();
    const bool geometric = p.geometry == HollowGeometry::geometric;
    if (geometric)
    {
        if (gradient == nullptr)
            throw std::invalid_argument("place_hollows: geometric hollows need a gradient raster");
        if (gradient->get_meta().n_rows != m.n_rows || gradient->get_meta().n_cols != m.n_cols)
            throw std::invalid_argument("place_hollows: the gradient raster is not on the flow grid");
        if (!(std::isfinite(p.critical_gradient) && p.critical_gradient >= 0.0) || !positive_finite(p.colluvium_depth_m))
            throw std::invalid_argument("place_hollows: critical_gradient must be >= 0 and colluvium_depth_m > 0");
    }
    else if (!positive_finite(p.capacity_m3))
        throw std::invalid_argument("place_hollows: capacity_m3 must be positive");

    const double cell_area = m.cell_size * m.pixel_height();
    const std::int64_t n = static_cast<std::int64_t>(m.n_rows) * m.n_cols;

    // First-order links: no link drains into them.
    std::int32_t max_link = -1;
    for (std::int32_t l : net.links()) max_link = std::max(max_link, l);
    std::vector<std::uint8_t> fed(static_cast<std::size_t>(max_link + 1), 0);
    for (std::int32_t l : net.links())
        if (net.link_receiver(l) >= 0) fed[net.link_receiver(l)] = 1;

    HollowSet out;
    std::vector<std::uint8_t> in_patch;
    if (geometric) in_patch.assign(static_cast<std::size_t>(n), 0);
    const float* g = geometric ? gradient->get_data_array().data() : nullptr;
    const std::uint8_t* gm = geometric ? gradient->get_mask_array().data() : nullptr;

    for (std::int32_t l : net.links())
    {
        if (fed[l]) continue;
        ++out.n_first_order_heads;
        Hollow h;
        h.link = l;
        h.head = net.link_pixels(l).front();
        const lsdtt_flat_index_slice up = flow.upslope_nodes(h.head);
        h.n_upslope = static_cast<std::int64_t>(up.size());
        if (geometric)
        {
            // The slice is a preorder DFS: every pixel comes after its receiver.
            for (std::size_t i = 1; i < up.size(); ++i)
            {
                const std::int64_t k = up[i];
                const std::int64_t r = flow.receiver_of_unchecked(k);
                const bool joined = r == h.head || in_patch[r] != 0;
                if (joined && gm[k] != 0 && std::isfinite(g[k]) && g[k] > p.critical_gradient)
                {
                    in_patch[k] = 1;
                    h.patch.push_back(k);
                }
            }
            if (h.patch.empty()) { ++out.n_heads_without_hollow; continue; }
            h.capacity_m3 = static_cast<double>(h.patch.size()) * cell_area * p.colluvium_depth_m;
        }
        else
            h.capacity_m3 = p.capacity_m3;
        out.hollows.push_back(std::move(h));
    }
    return out;
}

std::vector<std::int32_t> hollow_patch_index(const HollowSet& set, std::int64_t n_pixels)
{
    std::vector<std::int32_t> idx(static_cast<std::size_t>(n_pixels), -1);
    for (std::size_t i = 0; i < set.hollows.size(); ++i)
        for (std::int64_t k : set.hollows[i].patch) idx[k] = static_cast<std::int32_t>(i);
    return idx;
}

}  // namespace cosmo_storage
}  // namespace lsdtt
