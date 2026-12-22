"""The eleven figures and calculation stages used by the study."""

from dataclasses import dataclass

OBS_SETUP = ("observations_setup", "observations_load_sections")
SSH_SETUP = OBS_SETUP + ("observations_altimetry_section_compare",)
SSH_PROXY_SETUP = SSH_SETUP + ("observations_ssh_proxy_regression",)
VMP_SETUP = OBS_SETUP + ("vmp_prepare_matched",)


@dataclass(frozen=True)
class FigureTarget:
    description: str
    stages: tuple[str, ...]
    panel: str
    filename: str
    transport_upsample: int | None = None


FIGURE_TARGETS = {
    "fig01": FigureTarget(
        "Regional circulation and bathymetry",
        ("observations_setup", "observations_plot_regional_context"),
        "regional_bathymetry_circulation_context.png",
        "fig01_regional_context.png",
    ),
    "fig02": FigureTarget(
        "CTD positions and VMP availability",
        OBS_SETUP + ("observations_section_diagnostics", "observations_plot_cruise_sampling"),
        "farox25_section_locations_occupations.png",
        "fig02_farox25_section_locations_occupations.png",
    ),
    "fig03": FigureTarget(
        "Observed hydrography and velocity",
        OBS_SETUP + ("observations_section_diagnostics", "observations_plot_synoptic_sections"),
        "observed_synoptic_hydrography_velocity_sections.png",
        "fig03_observed_velocity.png",
    ),
    "fig04": FigureTarget(
        "Mean cruise ADT and upper-ocean currents",
        OBS_SETUP + ("observations_section_diagnostics", "observations_plot_cruise_adt"),
        "observed_mean_adt_surface_velocity_2025_07_04_08.png",
        "fig04_mean_adt_surface_velocity.png",
    ),
    "fig05": FigureTarget(
        "Directional layer transports",
        OBS_SETUP
        + ("observations_transport_components", "observations_plot_transport_unidirectionality"),
        "observed_directional_layer_transport.png",
        "fig05_transport_recirculation.png",
    ),
    "fig06": FigureTarget(
        "Direct dissipation and the zero-storage requirement",
        VMP_SETUP
        + (
            "observations_control_volume_areas",
            "observations_transport_reaches",
            "observations_layer_transport",
            "observations_bulk_mixing",
            "observations_vmp_mixing",
        ),
        "vmp_epsilon_ts_bulk_comparison.png",
        "fig06_bulk_mixing.png",
    ),
    "fig07": FigureTarget(
        "SSH and observed interface depth",
        SSH_SETUP + ("observations_ssh_proxy_sections",),
        "observed_ssh_altimetry_pycnocline_sections.png",
        "fig07_ssh_proxy.png",
    ),
    "fig08": FigureTarget(
        "Observed volume budget",
        SSH_PROXY_SETUP
        + (
            "observations_control_volume_areas",
            "observations_transport_reaches",
            "observations_layer_transport",
            "observations_volume_timeseries",
            "observations_volume_tendency",
            "observations_volume_budget",
            "observations_plot_volume_budget",
        ),
        "observed_dense_water_volume_budget.png",
        "fig08_observed_volume_budget.png",
    ),
    "fig09": FigureTarget(
        "Model hydrography and velocity on the four sections",
        OBS_SETUP
        + (
            "observations_transport_components",
            "enatl_prepare_exact_sections",
            "enatl_density_threshold_calibration",
            "enatl_section_comparison",
            "model_comparison_manuscript_statistics",
            "enatl_plot_exact_sections",
        ),
        "enatl60_farox_exact_section_annual_means.png",
        "fig09_model_crosssections.png",
    ),
    "fig10": FigureTarget(
        "Model budget and DUACS storage tendency",
        SSH_PROXY_SETUP
        + (
            "enatl_prepare_budget",
            "enatl_budget_tables",
            "duacs_volume_proxy",
            "enatl_plot_budget",
        ),
        "enatl60_dense_layer_budget_timeseries.png",
        "fig10_model_budget.png",
    ),
    "fig11": FigureTarget(
        "Downstream evolution and dense-water inventory",
        SSH_PROXY_SETUP
        + (
            "observations_transport_components",
            "enatl_prepare_budget",
            "duacs_volume_proxy",
            "enatl_prepare_exact_sections",
            "enatl_along_channel",
        ),
        "enatl60_along_channel_diagnostics.png",
        "fig11_along_channel.png",
        transport_upsample=8,
    ),
}

NUMBER_STAGES = SSH_PROXY_SETUP + (
    "observations_control_volume_areas",
    "observations_transport_reaches",
    "observations_transport_components",
    "observations_layer_transport",
    "observations_bulk_mixing",
    "vmp_prepare_matched",
    "observations_vmp_mixing",
    "observations_section_diagnostics",
    "observations_volume_timeseries",
    "observations_volume_tendency",
    "observations_volume_budget",
    "enatl_prepare_budget",
    "enatl_budget_tables",
    "enatl_prepare_exact_sections",
    "enatl_density_threshold_calibration",
    "enatl_section_comparison",
    "duacs_volume_proxy",
    "observed_summary_manuscript_statistics",
    "model_comparison_manuscript_statistics",
    "storage_proxy_manuscript_statistics",
    "synthesis_manuscript_statistics",
)
