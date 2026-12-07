// lsdtt_cosmo_storage_hollow_cpu.hpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// -----------------------------------------------------------------------------
// Hollows of the cosmogenic sand-storage tracer: where they are and how much
// they hold.
//
// PLACEMENT. One hollow at the head (upslope tip) of every first-order channel
// of the storage network: the head pixel of every link that no other link
// feeds. The number of hollows is therefore set by the channel-initiation
// threshold. The hollow traps from the sediment the head pixel receives from
// its upslope pixels (StorageNetwork::lateral at the head).
//
// CAPACITY, two end members:
//   prescribed  every hollow holds capacity_m3.
//   geometric   the hollow is the PATCH of pixels upslope of the head that are
//               steeper than critical_gradient and connected to the head
//               through steep pixels along their D8 flow paths: a pixel is in
//               the patch if its gradient exceeds the critical value and its
//               D8 receiver is the head or is itself in the patch. Capacity =
//               patch area x colluvium_depth_m. A head with no steep donor has
//               no patch and no hollow.
// The gradient is any per-pixel gradient raster (m/m) on the flow grid; the
// CLI passes the 3x3 surface gradient. NaN / nodata pixels are never steep.
// -----------------------------------------------------------------------------

#ifndef LSDTT_COSMO_STORAGE_HOLLOW_CPU_HPP
#define LSDTT_COSMO_STORAGE_HOLLOW_CPU_HPP

#include <cstdint>
#include <vector>

namespace lsdtt
{

class lsdtt_flow_base;
class lsdtt_raster_cpu;

namespace cosmo_storage
{

class StorageNetwork;

enum class HollowGeometry
{
    prescribed,
    geometric
};

struct HollowPlacementParams
{
    HollowGeometry geometry = HollowGeometry::prescribed;
    double capacity_m3 = 500.0;          // prescribed
    double critical_gradient = 0.4;      // geometric, m/m
    double colluvium_depth_m = 1.0;      // geometric
};

struct Hollow
{
    std::int64_t head = -1;              // flat index of the channel head pixel
    std::int32_t link = -1;              // the first-order link it feeds
    std::int64_t n_upslope = 0;          // pixels draining through the head, head included
    std::vector<std::int64_t> patch;     // geometric: patch pixels (flat), empty if prescribed
    double capacity_m3 = 0.0;
};

struct HollowSet
{
    std::vector<Hollow> hollows;         // in the order of the network's links
    std::int64_t n_first_order_heads = 0;
    std::int64_t n_heads_without_hollow = 0;   // geometric heads with no steep patch
};

// Throws std::invalid_argument if the flow has no s_vector, the gradient is
// missing (geometric) or not on the flow's grid, or a parameter is not
// positive and finite.
HollowSet place_hollows(const lsdtt_flow_base& flow,
                        const StorageNetwork& net,
                        const lsdtt_raster_cpu* gradient,
                        const HollowPlacementParams& p);

// Per pixel: index into set.hollows of the hollow whose patch holds it, -1
// elsewhere (geometric patches only).
std::vector<std::int32_t> hollow_patch_index(const HollowSet& set, std::int64_t n_pixels);

}  // namespace cosmo_storage
}  // namespace lsdtt

#endif
