// lsdtt-cosmo-storage.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// -----------------------------------------------------------------------------
// lsdtt-cosmo-storage
//
// Cosmogenic nuclides in river sand that has been stored in valley deposits.
// EXPERIMENTAL and held out of the wheel and the CLI reference
// (tools/experimental_clis.txt) while its algorithms are still changing.
//
// analysis_mode: detectability (Stage 0, the only mode so far)
//   Idealised single-site histories, no landscape: storage at depth for a
//   time, then mixing with unstored grains; a step change in erosion rate; and
//   landslide supply. Every case is reported as concentrations, the
//   C-14/Be-10 and Al-26/Be-10 ratios, apparent (steady-state) erosion rates,
//   two-isotope-diagram coordinates and detectability flags.
//
// Outputs (CSV, write_path + write_fname + suffix):
//   _detectability_summary.csv   site production, tau_eff, muon shares, crossover
//   _detectability_storage.csv   storage cases
//   _detectability_step_change.csv
//   _detectability_landslide.csv
//   _detectability_island.csv    steady-erosion and constant-exposure lines
//
// Usage:
//   lsdtt-cosmo-storage <path> <parameter_file>
//   lsdtt-cosmo-storage <parameter_file>
//   lsdtt-cosmo-storage -h
// -----------------------------------------------------------------------------

#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

#include "../src/core/lsdtt_common_parameters.hpp"
#include "../src/core/lsdtt_exe_path.hpp"
#include "../src/core/lsdtt_param_parser.hpp"
#include "../src/core/lsdtt_run_record.hpp"
#include "../src/cpu/lsdtt_cosmo_storage_detectability_cpu.hpp"
#include "../src/cpu/lsdtt_crn_parameters.hpp"

static const std::string k_status    = "experimental";
static const std::string k_citation  = lsdtt::lsdtt3_citation_url();
static const std::string k_tool_name = "lsdtt-cosmo-storage";

static void print_banner()
{
    std::cout
        << "=========================================================\n"
        << "|| Welcome to lsdtt-cosmo-storage                      ||\n"
        << "|| Cosmogenic nuclides in sand stored in valleys       ||\n"
        << "|| Part of lsdtt3 by Simon M. Mudd                     ||\n"
        << "=========================================================\n"
        << "|| lsdtt3 version : " << lsdtt::lsdtt3_package_version() << "\n"
        << "|| Status         : " << k_status
        << (k_status == "stable" ? "" : " -- not yet fully tested") << "\n"
        << "=========================================================\n"
        << "|| Citation : " << k_citation << "\n"
        << "|| -h       : help explaining the parameters\n"
        << "=========================================================\n\n";
}

int main(int argc, char* argv[])
{
    using namespace lsdtt::cosmo_storage;

    if (!lsdtt::lsdtt_param_parser::help_json_requested(argc, argv))
        print_banner();

    lsdtt::lsdtt_cli_args cli_args = lsdtt::lsdtt_param_parser::parse_args_deferred(
        argc, argv, k_tool_name, k_status, k_citation);

    std::map<std::string, bool>        bool_default_map;
    std::map<std::string, float>       float_default_map;
    std::map<std::string, int>         int_default_map;
    std::map<std::string, std::string> string_default_map;
    lsdtt::lsdtt_help_registry help_map;

    // --- Analysis ------------------------------------------------------------
    string_default_map["analysis_mode"] = "detectability";
    help_map["analysis_mode"] = {"string","detectability",
        "Which analysis to run. Only detectability exists so far.",
        "detectability = idealised single-site histories (storage, step change, "
        "landslide supply) and whether their effect on Be-10 and on C-14/Be-10 "
        "exceeds the detection limit.",
        "Analysis", "param", ""};

    // --- Production (same names and meanings as lsdtt-cosmo-prediction) ------
    string_default_map["muon_scheme"] = "BraucherBorchers";
    help_map["muon_scheme"] = {"string","BraucherBorchers",
        "Muon production scheme.",
        "Braucher, BraucherBorchers, Granger, Schaller, newCRONUS, "
        "cronusEmulatorSt, cronusEmulatorLSDn. cronusEmulatorSt needs "
        "scaling_scheme stone and cronusEmulatorLSDn needs lsdn. lsdtt3 otherwise "
        "uses the emulator schemes for steady state only; burial and step changes "
        "with them are a new use of the emulator production.",
        "Production", "param", ""};

    string_default_map["scaling_scheme"] = "stone";
    help_map["scaling_scheme"] = {"string","stone",
        "Production-rate scaling scheme: stone or lsdn.",
        "stone = Stone (2000)/Lal, one factor for every nuclide. lsdn = Lifton, "
        "Sato & Dunai (2014), nuclide-specific, so the C-14/Be-10 production ratio "
        "changes with elevation and latitude; needs the LSDn grids in "
        "crn_parameters.nc.",
        "Production", "param", ""};

    string_default_map["atmosphere"] = "ERA40";
    help_map["atmosphere"] = {"string","ERA40",
        "Atmosphere model: ERA40 (default), NCEP, or standard.",
        "ERA40 and NCEP fall back to the standard atmosphere if their grids are "
        "absent; the summary CSV reports which was used.",
        "Production", "param", ""};

    string_default_map["crn_nc_fname"] = "";
    help_map["crn_nc_fname"] = {"string","",
        "crn_parameters.nc, relative to read_path.",
        "Leave empty to use the crn_parameters.nc bundled with lsdtt3.",
        "Production", "param", ""};

    bool_default_map["run_production_comparison"] = false;
    help_map["run_production_comparison"] = {"bool","false",
        "Run four production choices instead of the one set above.",
        "stone + BraucherBorchers, lsdn + BraucherBorchers, stone + "
        "cronusEmulatorSt and lsdn + cronusEmulatorLSDn, written to the same "
        "CSVs. Each row names its scaling and muon scheme.",
        "Production", "switch", ""};

    // --- Sites ---------------------------------------------------------------
    string_default_map["site_names"] = "sea_level_60N,alps_2000m_46N,altiplano_4000m_17S";
    help_map["site_names"] = {"string","sea_level_60N,alps_2000m_46N,altiplano_4000m_17S",
        "Comma-separated names of the source sites.",
        "One entry per site; the latitude, longitude, elevation and shielding "
        "lists must have the same length.",
        "Sites", "param", ""};

    string_default_map["site_latitudes_degrees"] = "60.4,46.5,-17.0";
    help_map["site_latitudes_degrees"] = {"string","60.4,46.5,-17.0",
        "Comma-separated site latitudes (WGS84 degrees).", "",
        "Sites", "param", ""};

    string_default_map["site_longitudes_degrees"] = "5.3,8.0,-67.5";
    help_map["site_longitudes_degrees"] = {"string","5.3,8.0,-67.5",
        "Comma-separated site longitudes (WGS84 degrees).",
        "Used by the ERA40/NCEP atmosphere and by LSDn scaling.",
        "Sites", "param", ""};

    string_default_map["site_elevations_metres"] = "0,2000,4000";
    help_map["site_elevations_metres"] = {"string","0,2000,4000",
        "Comma-separated source-site elevations (metres).", "",
        "Sites", "param", ""};

    string_default_map["site_topographic_shielding_values"] = "1,1,1";
    help_map["site_topographic_shielding_values"] = {"string","1,1,1",
        "Comma-separated topographic shielding factors (0-1) of the source sites.", "",
        "Sites", "param", ""};

    // --- Storage cases -------------------------------------------------------
    string_default_map["erosion_rates_mm_kyr"] = "10,30,100,300,1000,3000";
    help_map["erosion_rates_mm_kyr"] = {"string","10,30,100,300,1000,3000",
        "Comma-separated true source erosion rates (mm/kyr).",
        "Inherited concentrations are the steady state at these rates.",
        "Storage", "param", ""};

    string_default_map["storage_depths_metres"] = "0.25,0.5,1,2,5,10,20";
    help_map["storage_depths_metres"] = {"string","0.25,0.5,1,2,5,10,20",
        "Comma-separated burial depths (metres of fill).", "",
        "Storage", "param", ""};

    string_default_map["storage_times_yr"] = "10,30,100,300,1000,3000,10000,30000";
    help_map["storage_times_yr"] = {"string","10,30,100,300,1000,3000,10000,30000",
        "Comma-separated storage durations (yr).", "",
        "Storage", "param", ""};

    string_default_map["stored_fractions"] = "0.1,0.25,0.5,1";
    help_map["stored_fractions"] = {"string","0.1,0.25,0.5,1",
        "Comma-separated fractions (by quartz mass) of the sample that was stored.",
        "The rest comes straight from the source at its steady state.",
        "Storage", "param", ""};

    string_default_map["store_elevation_drops_metres"] = "0,500,1500";
    help_map["store_elevation_drops_metres"] = {"string","0,500,1500",
        "Comma-separated heights of the store below its source (metres).",
        "Production during storage uses the store's elevation. Drops that would "
        "put a store below sea level are skipped.",
        "Storage", "param", ""};

    string_default_map["store_topographic_shielding_values"] = "1,0.9";
    help_map["store_topographic_shielding_values"] = {"string","1,0.9",
        "Comma-separated topographic shielding factors (0-1) of the store.",
        "Confined valleys shield their floors.",
        "Storage", "param", ""};

    float_default_map["rock_density_kg_m3"] = 2650.0f;
    help_map["rock_density_kg_m3"] = {"float","2650",
        "Rock density (kg/m3), for erosion rates and landslide depths.", "",
        "Storage", "param", ""};

    float_default_map["fill_density_kg_m3"] = 1800.0f;
    help_map["fill_density_kg_m3"] = {"float","1800",
        "Bulk density of the valley fill (kg/m3), for burial depths.", "",
        "Storage", "param", ""};

    // --- Comparison cases ----------------------------------------------------
    string_default_map["step_change_factors"] = "0.25,0.5,2,4,10";
    help_map["step_change_factors"] = {"string","0.25,0.5,2,4,10",
        "Comma-separated ratios of new to old erosion rate for the step changes.", "",
        "Comparison", "param", ""};

    string_default_map["step_change_times_yr"] = "30,100,300,1000,3000,10000,30000";
    help_map["step_change_times_yr"] = {"string","30,100,300,1000,3000,10000,30000",
        "Comma-separated times since the step change (yr).", "",
        "Comparison", "param", ""};

    string_default_map["landslide_depths_metres"] = "1,2,5,10,20";
    help_map["landslide_depths_metres"] = {"string","1,2,5,10,20",
        "Comma-separated landslide depths (metres of rock).",
        "Landslide material is the steady profile averaged from the surface to "
        "this depth.",
        "Comparison", "param", ""};

    string_default_map["landslide_fractions"] = "0.1,0.25,0.5,1";
    help_map["landslide_fractions"] = {"string","0.1,0.25,0.5,1",
        "Comma-separated fractions (by quartz mass) of the sample from landslides.", "",
        "Comparison", "param", ""};

    // --- Detection -----------------------------------------------------------
    float_default_map["be10_relative_uncertainty"] = 0.03f;
    help_map["be10_relative_uncertainty"] = {"float","0.03",
        "Relative analytical uncertainty of Be-10 (negative = not set).",
        "A change is flagged detectable when it exceeds this plus "
        "detection_buffer.",
        "Detection", "param", ""};

    float_default_map["c14_relative_uncertainty"] = 0.03f;
    help_map["c14_relative_uncertainty"] = {"float","0.03",
        "Relative analytical uncertainty of C-14 (negative = not set).",
        "Same default as Be-10. The C-14/Be-10 ratio limit is the two combined in "
        "quadrature, plus detection_buffer.",
        "Detection", "param", ""};

    float_default_map["al26_relative_uncertainty"] = -1.0f;
    help_map["al26_relative_uncertainty"] = {"float","-1",
        "Relative analytical uncertainty of Al-26 (negative = not set).",
        "When not set, the Al-26/Be-10 flags are nan.",
        "Detection", "param", ""};

    float_default_map["detection_buffer"] = 0.0f;
    help_map["detection_buffer"] = {"float","0",
        "Extra relative margin added to every detection limit.", "",
        "Detection", "param", ""};

    if (cli_args.help_requested)
    {
        lsdtt::lsdtt_param_parser::print_terminal_help(
            k_tool_name, k_status, k_citation, help_map, cli_args);
        return 0;
    }

    lsdtt::lsdtt_run_record run_record(k_tool_name, argc, argv);

    lsdtt::lsdtt_param_parser pp;
    try
    {
        pp = lsdtt::lsdtt_param_parser(cli_args.path, cli_args.fname);
    }
    catch (const std::exception& e)
    {
        std::cerr << "Error loading parameter file: " << e.what() << "\n";
        return 1;
    }
    pp.parse_all_parameters(float_default_map, int_default_map, bool_default_map,
                            string_default_map);
    auto bf = pp.get_bool_parameters();
    auto ff = pp.get_float_parameters();
    auto sf = pp.get_string_parameters();

    try
    {
        if (sf["analysis_mode"] != "detectability")
            throw std::invalid_argument("analysis_mode must be detectability (got \"" +
                                        sf["analysis_mode"] + "\")");

        // Sites
        const std::vector<std::string> names = pp.parse_string_vector("site_names");
        const std::vector<double> lats  = pp.parse_double_vector("site_latitudes_degrees");
        const std::vector<double> lons  = pp.parse_double_vector("site_longitudes_degrees");
        const std::vector<double> elevs = pp.parse_double_vector("site_elevations_metres");
        const std::vector<double> topos =
            pp.parse_double_vector("site_topographic_shielding_values");
        if (names.empty() || lats.size() != names.size() || lons.size() != names.size() ||
            elevs.size() != names.size() || topos.size() != names.size())
            throw std::invalid_argument(
                "site_names, site_latitudes_degrees, site_longitudes_degrees, "
                "site_elevations_metres and site_topographic_shielding_values must "
                "all have the same, non-zero, number of entries");
        std::vector<NamedSite> sites;
        for (std::size_t i = 0; i < names.size(); ++i)
            sites.push_back({names[i], {lats[i], lons[i], elevs[i], topos[i]}});

        // Settings
        DetectabilitySettings s;
        s.rock_density_kg_m3       = ff["rock_density_kg_m3"];
        s.fill_density_kg_m3       = ff["fill_density_kg_m3"];
        s.erosion_rates_mm_kyr     = pp.parse_double_vector("erosion_rates_mm_kyr");
        s.storage_depths_m         = pp.parse_double_vector("storage_depths_metres");
        s.storage_times_yr         = pp.parse_double_vector("storage_times_yr");
        s.stored_fractions         = pp.parse_double_vector("stored_fractions");
        s.store_elevation_drops_m  = pp.parse_double_vector("store_elevation_drops_metres");
        s.store_topo_shielding     = pp.parse_double_vector("store_topographic_shielding_values");
        s.step_change_factors      = pp.parse_double_vector("step_change_factors");
        s.step_change_times_yr     = pp.parse_double_vector("step_change_times_yr");
        s.landslide_depths_m       = pp.parse_double_vector("landslide_depths_metres");
        s.landslide_fractions      = pp.parse_double_vector("landslide_fractions");
        s.be10_relative_uncertainty = ff["be10_relative_uncertainty"];
        s.c14_relative_uncertainty  = ff["c14_relative_uncertainty"];
        s.al26_relative_uncertainty = ff["al26_relative_uncertainty"];
        s.detection_buffer          = ff["detection_buffer"];
        if (s.erosion_rates_mm_kyr.empty())
            throw std::invalid_argument("erosion_rates_mm_kyr is empty");
        for (double e : s.erosion_rates_mm_kyr)
            if (!(e > 0.0)) throw std::invalid_argument("erosion rates must be > 0");
        for (double f : s.stored_fractions)
            if (f < 0.0 || f > 1.0) throw std::invalid_argument("stored_fractions must be in [0,1]");
        for (double f : s.landslide_fractions)
            if (f < 0.0 || f > 1.0) throw std::invalid_argument("landslide_fractions must be in [0,1]");

        // Production data
        const std::string nc_path = sf["crn_nc_fname"].empty()
            ? lsdtt::default_crn_nc_path()
            : pp.get_read_path() + sf["crn_nc_fname"];
        lsdtt::CrnNcData nc;
        if (!nc_path.empty())
        {
            std::cout << "Loading CRN NC data: " << nc_path << "\n";
            nc = lsdtt::lsdtt_crn_parameters::load_nc_data(nc_path);
        }
        else
            std::cout << "No crn_parameters.nc found: standard atmosphere, stone only.\n";

        std::vector<ProductionChoice> choices;
        if (bf["run_production_comparison"])
            choices = {{"stone", "BraucherBorchers", sf["atmosphere"]},
                       {"lsdn", "BraucherBorchers", sf["atmosphere"]},
                       {"stone", "cronusEmulatorSt", sf["atmosphere"]},
                       {"lsdn", "cronusEmulatorLSDn", sf["atmosphere"]}};
        else
            choices = {{sf["scaling_scheme"], sf["muon_scheme"], sf["atmosphere"]}};
        for (const auto& c : choices) validate_production_choice(c, nc);

        DetectabilityFiles files{
            pp.make_output_path("_detectability_summary", ".csv"),
            pp.make_output_path("_detectability_storage", ".csv"),
            pp.make_output_path("_detectability_step_change", ".csv"),
            pp.make_output_path("_detectability_landslide", ".csv"),
            pp.make_output_path("_detectability_island", ".csv")};

        bool append = false;
        for (const auto& c : choices)
        {
            const DetectabilityCounts n = run_detectability_sweep(sites, c, nc, s, files, append);
            append = true;
            std::cout << c.scaling_scheme << " + " << c.muon_scheme << ": "
                      << n.n_storage << " storage, " << n.n_step << " step-change, "
                      << n.n_landslide << " landslide cases; "
                      << n.n_inversion_failures << " inversion failures; "
                      << n.n_skipped_store_below_sea_level
                      << " store settings skipped (below sea level)\n";
        }
        std::cout << "Wrote " << files.summary_csv << "\n      " << files.storage_csv
                  << "\n      " << files.step_change_csv << "\n      " << files.landslide_csv
                  << "\n      " << files.island_csv << "\n";
    }
    catch (const std::exception& e)
    {
        std::cerr << "FATAL: " << e.what() << "\n";
        return 1;
    }

    pp.print_help(help_map, pp.get_write_fname() + "_README", k_status, k_citation);
    pp.print_parameters();
    std::cout << "\nlsdtt-cosmo-storage: done.\n";
    return run_record.succeed();
}
