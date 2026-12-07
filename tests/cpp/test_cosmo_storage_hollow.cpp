// test_cosmo_storage_hollow.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
//
// -----------------------------------------------------------------------------
// Hollow placement of the cosmogenic sand-storage tracer (place_hollows).
//
//   H1  Count. On a tilted diamond-square network (threshold 40 pixels): one
//       hollow per first-order channel head; every head is a channel pixel
//       with no channel pixel upslope of it, and every such channel pixel is a
//       head (so the count is set by the initiation threshold); prescribed
//       capacity on every hollow                                   (property)
//   H2  Plane. A plane falling 0.5 m/m to the south, gradient raster 0.5
//       south of row R0 and 0.2 north of it, critical 0.4: each head's patch
//       is exactly the pixels of its column between R0 and the head, and
//       capacity = patch size x cell area x depth          (exact_solution)
//   H3  Patch = an independent breadth-first search over D8 donors from the
//       head through steep pixels, on the diamond-square network with its 3x3
//       surface gradient (tilt 0.3, relief 150 m), at critical 0.2, 0.4, 0.6; patches nest as the
//       critical gradient falls; patches of different hollows never overlap;
//       hollow_patch_index agrees                                  (property)
//   H4  Critical gradient above every pixel's gradient: no hollows, every head
//       counted as without one. Critical 0 (any slope): every head with a
//       sloping donor has a hollow                                 (property)
//   H5  Bad input is refused: no s_vector, no gradient, a gradient on another
//       grid, non-positive capacity or depth, negative critical     (negative)
// -----------------------------------------------------------------------------

#include <algorithm>
#include <cmath>
#include <deque>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include "../../src/cpu/lsdtt_cosmo_storage_hollow_cpu.hpp"
#include "../../src/cpu/lsdtt_raster_surface_metrics_cpu.hpp"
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

double one(int, int, double) { return 1.0; }
double erate(int, int, double) { return 0.02; }

struct Net
{
    lsdtt_raster_cpu dem;
    std::unique_ptr<lsdtt_flowinfo> flow;
    std::unique_ptr<lsdtt_junction_network_cpu> jn;
    std::unique_ptr<StorageNetwork> net;
};

Net make(lsdtt_raster_cpu dem, int threshold)
{
    Net g;
    g.dem = std::move(dem);
    lsdtt_flowinfo_options fo;
    fo.boundary_conditions = "bbbb";
    fo.build_topological_order = true;
    fo.build_s_vector = true;
    g.flow = std::make_unique<lsdtt_flowinfo>(g.dem.get_data_array(), g.dem.get_mask_array(),
                                              g.dem.get_meta(), fo);
    g.jn = std::make_unique<lsdtt_junction_network_cpu>(*g.flow, g.flow->get_sources_index_threshold(threshold));
    const lsdtt_raster_cpu c = cosmo_storage_test::field(g.dem, one);
    const lsdtt_raster_cpu e = cosmo_storage_test::field(g.dem, erate);
    const NetworkSources s = build_network_sources(MultiNuclideRasters{c, c, c}, e, WeightKind::erosion_eff, e);
    g.net = std::make_unique<StorageNetwork>(*g.flow, *g.jn, s);
    return g;
}

lsdtt_raster_cpu diamond_square(double tilt = 0.08, double relief = 25.0)
{
    const int nr = 129, nc = 129;
    lsdtt_raster_cpu ds = generate_diamond_square_surface(nr, nc, 30.0, 7, 0.55, 1.0, 0.0, relief);
    auto& z = ds.get_data_array();
    for (int r = 0; r < nr; ++r)
        for (int c = 0; c < nc; ++c) z(r, c) += static_cast<float>(tilt * 30.0 * (nr - r));
    return fill_pits(ds, 0.0001f);
}

// Independent patch: breadth-first over D8 donors (neighbours whose receiver
// is the current pixel) from the head, through pixels steeper than sc.
std::vector<std::int64_t> bfs_patch(const lsdtt_flowinfo& f, const lsdtt_raster_cpu& grad,
                                    std::int64_t head, double sc)
{
    const int nr = f.n_rows(), nc = f.n_cols();
    std::vector<std::int64_t> out;
    std::deque<std::int64_t> q{head};
    while (!q.empty())
    {
        const std::int64_t k = q.front();
        q.pop_front();
        const int r = static_cast<int>(k / nc), c = static_cast<int>(k % nc);
        for (int dr = -1; dr <= 1; ++dr)
            for (int dc = -1; dc <= 1; ++dc)
            {
                const int rr = r + dr, cc = c + dc;
                if ((dr == 0 && dc == 0) || rr < 0 || cc < 0 || rr >= nr || cc >= nc) continue;
                const std::int64_t d = static_cast<std::int64_t>(rr) * nc + cc;
                if (!f.is_valid_cell(d) || f.receiver_of_unchecked(d) != k || d == k) continue;
                const float gv = grad.get_data_array()(rr, cc);
                if (!grad.get_mask_array()(rr, cc) || !(gv > sc)) continue;
                out.push_back(d);
                q.push_back(d);
            }
    }
    std::sort(out.begin(), out.end());
    return out;
}

void h1()
{
    const Net g = make(diamond_square(), 40);
    HollowPlacementParams p;
    p.capacity_m3 = 321.0;
    const HollowSet s = place_hollows(*g.flow, *g.net, nullptr, p);
    // Channel pixels with no channel pixel upslope.
    std::vector<std::int64_t> tips;
    for (std::int64_t k : g.net->channel_order())
    {
        bool alone = true;
        const auto up = g.flow->upslope_nodes(k);
        for (std::size_t i = 1; i < up.size() && alone; ++i) alone = g.net->channel_index(up[i]) < 0;
        if (alone) tips.push_back(k);
    }
    std::vector<std::int64_t> heads;
    bool cap = true;
    for (const Hollow& h : s.hollows) { heads.push_back(h.head); cap = cap && h.capacity_m3 == 321.0 && h.patch.empty(); }
    std::sort(tips.begin(), tips.end());
    std::sort(heads.begin(), heads.end());
    std::cout << "H1: " << g.net->links().size() << " links, " << s.n_first_order_heads << " first-order heads, "
              << s.hollows.size() << " hollows, " << tips.size() << " channel tips\n";
    check(s.n_first_order_heads > 20 && static_cast<std::int64_t>(s.hollows.size()) == s.n_first_order_heads
              && s.n_heads_without_hollow == 0, "H1 one prescribed hollow per first-order head");
    check(heads == tips, "H1 heads = channel pixels with no channel upslope");
    check(cap, "H1 prescribed capacity on every hollow, no patch");
}

void h2()
{
    const int nr = 60, nc = 12, r0 = 20;
    const double dx = 10.0;
    lsdtt_raster_cpu ds = generate_diamond_square_surface(nr, nc, dx, 1, 0.5, 1.0, 0.0, 0.0);
    auto& z = ds.get_data_array();
    for (int r = 0; r < nr; ++r)
        for (int c = 0; c < nc; ++c) z(r, c) = static_cast<float>(0.5 * dx * (nr - r));
    const Net g = make(ds, 30);
    lsdtt_raster_cpu grad = cosmo_storage_test::field(g.dem, one);
    for (int r = 0; r < nr; ++r)
        for (int c = 0; c < nc; ++c) grad.get_data_array()(r, c) = r >= r0 ? 0.5f : 0.2f;
    HollowPlacementParams p;
    p.geometry = HollowGeometry::geometric;
    p.critical_gradient = 0.4;
    p.colluvium_depth_m = 1.5;
    const HollowSet s = place_hollows(*g.flow, *g.net, &grad, p);
    bool exact = true;
    for (const Hollow& h : s.hollows)
    {
        const int hr = static_cast<int>(h.head / nc), hc = static_cast<int>(h.head % nc);
        int top = hr;
        for (std::int64_t k : g.flow->upslope_nodes(h.head))
        {
            exact = exact && (k % nc) == hc;   // flow is straight down each column
            top = std::min(top, static_cast<int>(k / nc));
        }
        std::vector<std::int64_t> want;
        for (int r = std::max(r0, top); r < hr; ++r) want.push_back(static_cast<std::int64_t>(r) * nc + hc);
        std::vector<std::int64_t> got = h.patch;
        std::sort(got.begin(), got.end());
        exact = exact && got == want && h.capacity_m3 == static_cast<double>(want.size()) * dx * dx * 1.5;
    }
    std::cout << "H2: " << s.n_first_order_heads << " heads, " << s.hollows.size() << " hollows, patch "
              << (s.hollows.empty() ? 0 : s.hollows.front().patch.size()) << " pixels\n";
    check(s.n_first_order_heads >= 8 && static_cast<std::int64_t>(s.hollows.size()) == s.n_first_order_heads,
          "H2 a hollow at every head");
    check(exact, "H2 patch = column pixels from R0 to the head; capacity = n x area x depth");
}

void h3_h4()
{
    const Net g = make(diamond_square(0.3, 150.0), 40);
    const lsdtt_raster_cpu grad = compute_gradient_magnitude_3x3_square(g.dem);
    const std::int64_t n = static_cast<std::int64_t>(g.dem.get_meta().n_rows) * g.dem.get_meta().n_cols;
    HollowPlacementParams p;
    p.geometry = HollowGeometry::geometric;
    std::vector<std::vector<std::int64_t>> prev;   // per head, at the previous (higher) critical value
    bool same = true, nested = true, disjoint = true, index_ok = true;
    for (double sc : {0.6, 0.4, 0.2})
    {
        p.critical_gradient = sc;
        const HollowSet s = place_hollows(*g.flow, *g.net, &grad, p);
        std::vector<std::vector<std::int64_t>> by_head(static_cast<std::size_t>(n));
        std::vector<int> owner(static_cast<std::size_t>(n), 0);
        std::size_t total = 0;
        for (const Hollow& h : s.hollows)
        {
            std::vector<std::int64_t> got = h.patch;
            std::sort(got.begin(), got.end());
            same = same && got == bfs_patch(*g.flow, grad, h.head, sc);
            for (std::int64_t k : got) ++owner[k];
            total += got.size();
            by_head[h.head] = got;
        }
        for (int o : owner) disjoint = disjoint && o <= 1;
        const std::vector<std::int32_t> idx = hollow_patch_index(s, n);
        std::size_t marked = 0;
        for (std::int64_t k = 0; k < n; ++k)
            if (idx[k] >= 0)
            {
                ++marked;
                const auto& pp = s.hollows[idx[k]].patch;
                index_ok = index_ok && std::find(pp.begin(), pp.end(), k) != pp.end();
            }
        index_ok = index_ok && marked == total;
        if (!prev.empty())
            for (std::int64_t k = 0; k < n; ++k)
                nested = nested && std::includes(by_head[k].begin(), by_head[k].end(), prev[k].begin(), prev[k].end());
        prev = by_head;
        std::cout << "H3: critical " << sc << ": " << s.hollows.size() << " of " << s.n_first_order_heads
                  << " heads have a hollow, " << total << " patch pixels\n";
    }
    check(same, "H3 patch = breadth-first search over D8 donors through steep pixels");
    check(nested, "H3 patches grow as the critical gradient falls");
    check(disjoint, "H3 patches never overlap");
    check(index_ok, "H3 hollow_patch_index agrees with the patches");

    p.critical_gradient = 1.0e6;
    const HollowSet none = place_hollows(*g.flow, *g.net, &grad, p);
    check(none.hollows.empty() && none.n_heads_without_hollow == none.n_first_order_heads
              && none.n_first_order_heads > 0, "H4 critical above every gradient: no hollows");
    p.critical_gradient = 0.0;
    const HollowSet all = place_hollows(*g.flow, *g.net, &grad, p);
    std::int64_t sloping = 0;
    for (std::int32_t l : g.net->links())
    {
        bool fed = false;
        for (std::int32_t m : g.net->links()) fed = fed || g.net->link_receiver(m) == l;
        if (!fed && !bfs_patch(*g.flow, grad, g.net->link_pixels(l).front(), 0.0).empty()) ++sloping;
    }
    std::cout << "H4: critical 0: " << all.hollows.size() << " hollows, " << sloping << " heads with a sloping donor\n";
    check(static_cast<std::int64_t>(all.hollows.size()) == sloping && sloping > 0,
          "H4 critical 0: a hollow at every head with a sloping donor");
}

template <class F>
bool throws(F f)
{
    try { f(); } catch (const std::invalid_argument&) { return true; }
    return false;
}

void h5()
{
    const Net g = make(diamond_square(), 40);
    lsdtt_flowinfo_options fo;
    fo.boundary_conditions = "bbbb";
    fo.build_topological_order = true;
    fo.build_s_vector = false;
    const lsdtt_flowinfo nos(g.dem.get_data_array(), g.dem.get_mask_array(), g.dem.get_meta(), fo);
    const lsdtt_raster_cpu grad = compute_gradient_magnitude_3x3_square(g.dem);
    lsdtt_raster_cpu small = generate_diamond_square_surface(33, 33, 30.0, 1, 0.5, 1.0, 0.0, 1.0);
    HollowPlacementParams geo;
    geo.geometry = HollowGeometry::geometric;
    HollowPlacementParams bad_cap;
    bad_cap.capacity_m3 = 0.0;
    HollowPlacementParams bad_depth = geo;
    bad_depth.colluvium_depth_m = -1.0;
    HollowPlacementParams bad_sc = geo;
    bad_sc.critical_gradient = -0.1;
    check(throws([&] { (void)place_hollows(nos, *g.net, nullptr, HollowPlacementParams{}); }), "H5 no s_vector");
    check(throws([&] { (void)place_hollows(*g.flow, *g.net, nullptr, geo); }), "H5 geometric without gradient");
    check(throws([&] { (void)place_hollows(*g.flow, *g.net, &small, geo); }), "H5 gradient on another grid");
    check(throws([&] { (void)place_hollows(*g.flow, *g.net, nullptr, bad_cap); }), "H5 zero capacity");
    check(throws([&] { (void)place_hollows(*g.flow, *g.net, &grad, bad_depth); }), "H5 negative depth");
    check(throws([&] { (void)place_hollows(*g.flow, *g.net, &grad, bad_sc); }), "H5 negative critical gradient");
}

}  // namespace

int main()
{
    try
    {
        h1();
        h2();
        h3_h4();
        h5();
    }
    catch (const std::exception& e)
    {
        std::cerr << "FAIL: unexpected exception: " << e.what() << "\n";
        return 1;
    }
    std::cout << g_checks << " checks, " << g_failures << " failures\n";
    return g_failures == 0 ? 0 : 1;
}
