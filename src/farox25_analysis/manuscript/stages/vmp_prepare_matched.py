"""Associate the released QC shear-bin estimates with processed CTD profiles."""
from farox25_analysis.paths import baseline_v4_enabled, released_input_path
from farox25_analysis.mixed_layer import mixed_layer_inventory, screen_vmp_below_mixed_layer
from farox25_analysis.vmp import converted_vmp_station_inventory, load_vmp_metadata
from farox25_analysis.vmp_ctd import (
    attach_vmp_to_ctd,
    build_density_coverage,
    build_stage4_coverage,
    load_ctd_station_profiles,
    summarize_stage4_profiles,
)

vmp_bins = pd.read_csv(released_input_path("data/intermediate/VMP/vmp_dissipation_bins.csv"))
vmp_profile_summary = pd.read_csv(
    released_input_path("data/intermediate/VMP/vmp_dissipation_profile_summary.csv")
)
vmp_metadata = load_vmp_metadata()
save_table(converted_vmp_station_inventory(), "farox25_vmp_cast_locations_figure02")
vmp_ctd_profiles, vmp_ctd_inventory = load_ctd_station_profiles()
vmp_matched = attach_vmp_to_ctd(
    vmp_bins, vmp_profile_summary, vmp_metadata, vmp_ctd_profiles
)
if not baseline_v4_enabled():
    vmp_mld = mixed_layer_inventory(vmp_ctd_profiles)
    vmp_matched = screen_vmp_below_mixed_layer(vmp_matched, vmp_mld)
    save_table(vmp_mld, "vmp_mixed_layer_depth_by_station")
vmp_matched_summary = summarize_stage4_profiles(vmp_matched)
vmp_coverage = build_stage4_coverage(
    vmp_matched, vmp_matched_summary, vmp_metadata, vmp_ctd_inventory
)
save_table(vmp_ctd_inventory, "vmp_ctd_station_inventory")
save_table(vmp_matched, "vmp_ctd_matched_bins")
save_table(vmp_matched_summary, "vmp_ctd_matchup_summary")
save_table(vmp_coverage, "vmp_ctd_coverage_summary")
save_table(build_density_coverage(vmp_matched), "vmp_ctd_density_coverage")
