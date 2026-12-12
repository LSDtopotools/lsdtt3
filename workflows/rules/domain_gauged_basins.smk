# gauged_basins: is each gauged basin's channel network one straight chi line?
#
# The chi step of the gauged-basin survey, for DEMs that are already on disk.
# The unit of work is a group: one DEM and the sample points inside it.
#   1. lsdtt-chi-analysis snaps each point by its reported area, makes its
#      basin, and scores one straight chi-elevation line over the m/n list;
#   2. when lsdviztools3 is found (see `figures`): the chi-elevation profile of
#      every scored basin with the misfit from that line under it.
#
# Configuration: config/gauged_basins.yaml. Outputs:
#   <io.root>/<run_id>/groups/<group>/   lsdtt-chi-analysis outputs
#   <io.root>/<run_id>/figures/          PNGs

import csv as _csv

GB = config.get("gauged_basins") or {}
GB_ON = config["analysis"]["module"] == "gauged_basins"
GB_DIR = f"{config['io']['root']}/{config['run_id']}"
GB_FIGURE_COMMAND = "lsdviz3-chi-linearity"


def gb_path(value, base=None):
    """Absolute path, with $VARIABLES expanded; relative to `base` when given."""
    value = os.path.expandvars(os.path.expanduser(str(value)))
    if "$" in value:
        raise ValueError(f"gauged_basins: environment variable not set in {value!r}")
    if base and not os.path.isabs(value):
        value = os.path.join(base, value)
    return workflow_path(value)


def gb_groups():
    """{group: {dem, points, lithology}} from groups_fname; paths in it are
    relative to the folder the table is in."""
    if not GB.get("groups_fname"):
        raise ValueError("gauged_basins.groups_fname is not set: give a CSV with the columns "
                         "group, dem_fname, points_fname")
    table = gb_path(GB["groups_fname"])
    wanted = set(str(g) for g in (GB.get("only_groups") or []))
    out = {}
    with open(table, newline="", encoding="utf-8-sig") as f:
        for row in _csv.DictReader(f):
            missing = [c for c in ("group", "dem_fname", "points_fname") if not (row.get(c) or "").strip()]
            if missing:
                raise ValueError(f"{table}: {', '.join(missing)} missing in {dict(row)}")
            name = row["group"].strip()
            if name in out:
                raise ValueError(f"{table}: group {name} is listed twice")
            base = os.path.dirname(table)
            lith = (row.get("lithology_fname") or "").strip()
            out[name] = {"dem": gb_path(row["dem_fname"].strip(), base),
                         "points": gb_path(row["points_fname"].strip(), base),
                         "lithology": gb_path(lith, base) if lith else None}
    unknown = sorted(wanted - set(out))
    if unknown:
        raise ValueError(f"gauged_basins.only_groups not in {table}: {', '.join(unknown)}")
    if wanted:
        out = {k: v for k, v in out.items() if k in wanted}
    if not out:
        raise ValueError(f"{table}: no groups")
    return out


GB_GROUPS = gb_groups() if GB_ON else {}


wildcard_constraints:
    gbgroup=item_name_pattern(GB_GROUPS)


def gb_figures():
    return bool(GB.get("chi_figures", True)) and lsdviz3_has(GB_FIGURE_COMMAND)


def gb_chi_text(wc):
    group = GB_GROUPS[wc.gbgroup]
    forced = {"sample_points_fname": group["points"],
              "write_sample_basin_chi_steady_state_tables": True}
    if group["lithology"]:
        forced["lithology_fname"] = group["lithology"]
    user = merged_cli_parameters("gauged_basins.chi_analysis", GB.get("chi_analysis"))
    if gb_figures():
        user["write_sample_basin_chi_steady_state_points"] = True    # what the figures draw
    return render_param_file(
        "gauged_basins.chi_analysis",
        io_block(group["dem"], f"{GB_DIR}/groups/{wc.gbgroup}", wc.gbgroup),
        user, forced, comment=f"gauged_basins workflow, run {config['run_id']}: lsdtt-chi-analysis")


# The parameter file is written by the shell command, not by a `run:` rule: that
# would start another Python process per group, which costs more than the chi
# analysis itself.
rule gauged_basins_chi:
    input:
        dem=lambda wc: GB_GROUPS[wc.gbgroup]["dem"],
        points=lambda wc: GB_GROUPS[wc.gbgroup]["points"]
    output:
        param=f"{GB_DIR}/groups/{{gbgroup}}/chi_analysis.param",
        basins=f"{GB_DIR}/groups/{{gbgroup}}/{{gbgroup}}_sample_basins.csv",
        scores=f"{GB_DIR}/groups/{{gbgroup}}/{{gbgroup}}_sample_basins_chi_steady_state.csv"
    log:
        f"{GB_DIR}/logs/{{gbgroup}}_chi_analysis.log"
    params:
        text=gb_chi_text,
        exe=lambda wc: lsdtt_exe("chi_analysis"),
        run_dir=lambda wc: f"{GB_DIR}/groups/{wc.gbgroup}",
        param_name="chi_analysis.param"
    message:
        "gauged_basins [{wildcards.gbgroup}]: lsdtt-chi-analysis"
    shell:
        "mkdir -p {params.run_dir} && printf '%s' {params.text:q} > {output.param} && " + CLI_SHELL


rule gauged_basins_chi_figures:
    input:
        scores=[f"{GB_DIR}/groups/{g}/{g}_sample_basins_chi_steady_state.csv" for g in GB_GROUPS]
    output:
        directory(f"{GB_DIR}/figures")
    log:
        f"{GB_DIR}/logs/figures_chi_linearity.log"
    params:
        options=GB.get("chi_figure_options") or {}
    message:
        "gauged_basins: chi-elevation profiles and misfits (lsdviztools3)"
    run:
        # A directory output: the number of pages depends on how many basins
        # were scored. Snakemake empties it before the rule runs.
        points = [p.replace("_chi_steady_state.csv", "_chi_steady_state_points.csv") for p in input.scores]
        # YAML reads an unquoted on / off as true / false.
        options = [x for key, value in params.options.items()
                   for x in ("--" + key.replace("_", "-"),
                             {True: "on", False: "off"}[value] if isinstance(value, bool) else str(value))]
        run_lsdviz3(log[0], GB_FIGURE_COMMAND, "--points", *points, "--out-dir", output[0],
                    "--out-prefix", config["run_id"], *options)


def gauged_basins_targets():
    if not GB_ON:
        return []
    outs = [f"{GB_DIR}/groups/{g}/{g}_sample_basins_chi_steady_state.csv" for g in GB_GROUPS]
    if gb_figures():
        outs.append(f"{GB_DIR}/figures")
    return outs


def gauged_basins_manifest():
    return [p for g in GB_GROUPS for p in (
        f"{GB_DIR}/groups/{g}/chi_analysis.param", f"{GB_DIR}/groups/{g}/{g}_sample_basins.csv",
        f"{GB_DIR}/groups/{g}/{g}_sample_basins_chi_steady_state.csv")]
