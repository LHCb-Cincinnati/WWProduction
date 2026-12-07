"""Analyze WW dilepton masses and NLO LHE PDF uncertainties.

The selected PDF spectra use Bare leptons and the forward e-mu fiducial
selection. The Born-versus-Bare comparison is deliberately inclusive so that
selection migration does not sculpt either mass distribution.

Example:
    conda run -n hep python analysis_pdfreweight_WW_MG5_NLO.py \
        ../.agents/skills/analysis/assets/ex_WW.root -p -o Ex_WW_PDF_Test
"""

# Standard library packages
import os
import sys

# Third-party packages
import awkward as ak
import boost_histogram as bh
import matplotlib
import numpy as np
import uproot
from hepunits.units import GeV
from matplotlib.ticker import MaxNLocator

matplotlib.use("AGG")

# Local packages
import AnalysisTools as at

import matplotlib.pyplot as plt


PDF_FAMILIES = {
    "PDF4LHC21": {
        "branch": "PDF_variation_PDF4LHC21_mc",
        "label": "PDF4LHC21 NNLO MC",
        "method": "ordered",
        "method_label": "68% CL ordered replica interval",
        "color": "purple",
    },
    "PDF4LHC15": {
        "branch": "PDF_variation_PDF4LHC15_nlo_mc",
        "label": "PDF4LHC15 NLO MC",
        "method": "ordered",
        "method_label": "68% CL ordered replica interval",
        "color": "#A65300",
    },
    "NNPDF31NLO": {
        "branch": "PDF_variation_NNPDF31_nlo_as_0118",
        "label": "NNPDF3.1 NLO",
        "method": "replica_stddev",
        "method_label": "68% CL replica standard deviation",
        "color": "green",
    },
    "MSHT20NLO": {
        "branch": "PDF_variation_MSHT20nlo_as118",
        "label": "MSHT20 NLO",
        "method": "asymmetric_hessian",
        "method_label": "68% CL asymmetric Hessian",
        "confidence_scale": 1.0,
        "color": "darkred",
    },
    "CT18NLO": {
        "branch": "PDF_variation_CT18NLO",
        "label": "CT18 NLO",
        "method": "asymmetric_hessian",
        "method_label": "68% CL asymmetric Hessian",
        "confidence_scale": 1.0 / 1.64485,
        "color": "blue",
    },
}

PDF_BINS = list(np.linspace(0, 100, 4)) + [150, 200, 2000]
LEGEND_FONT_SIZE = 18
NOMINAL_STATISTICAL_LAST_X = 250.0
CROSS_SECTION_Y_LABEL = r"$\sigma$ [fb]"


def make_weight_histogram(axis):
    """Create a one-dimensional weighted histogram.

    Args:
        axis (bh.axis.Axis): Histogram axis.

    Returns:
        bh.Histogram: Empty histogram with weighted storage.
    """

    return at.make_weight_histogram(axis)


def pdf_member_number(field_name):
    """Extract a PDF member number without requiring Python 3.9.

    Args:
        field_name (str): ROOT field name in the form ``PDFMemberN``.

    Returns:
        int: Numeric PDF member index.

    Raises:
        ValueError: If the field does not follow the required naming scheme.
    """

    return at.pdf_member_number(field_name)


def inspect_pdf_schema(file_names):
    """Read and cross-check PDF member fields in every input ROOT file.

    Args:
        file_names (list[str]): Input ROOT paths.

    Returns:
        tuple[dict[str, list[str]], str]: Numerically ordered member names by
        PDF family and the resolved CT09MCS branch name.

    Raises:
        KeyError: If a required tree or branch is missing.
        ValueError: If files disagree on their PDF member fields.
    """

    required_particle_branches = {
        "BornLepton",
        "BornAntiLepton",
        "BareLepton",
        "BareAntiLepton",
    }
    expected_members = None
    expected_ct09_branch = None
    for file_name in file_names:
        with uproot.open(file_name) as root_file:
            if "Tree" not in root_file:
                raise KeyError(f"ROOT file has no 'Tree': {file_name}")
            input_tree = root_file["Tree"]
            available_branches = set(input_tree.keys(recursive=False))
            missing_particles = required_particle_branches - available_branches
            if missing_particles:
                raise KeyError(
                    f"Missing particle branches in {file_name}: "
                    f"{sorted(missing_particles)}"
                )
            file_ct09_branch = at.resolve_ct09mcs_weight_branch(
                available_branches
            )

            file_members = {}
            for family, settings in PDF_FAMILIES.items():
                branch = settings["branch"]
                if branch not in available_branches:
                    raise KeyError(f"Missing PDF branch '{branch}' in {file_name}")
                fields = input_tree.arrays([branch], entry_stop=1)[branch].fields
                file_members[family] = sorted(
                    fields,
                    key=pdf_member_number,
                )
                if not file_members[family] or file_members[family][0] != "PDFMember0":
                    raise ValueError(
                        f"PDF branch '{branch}' has no PDFMember0 central value."
                    )

            if expected_members is None:
                expected_members = file_members
                expected_ct09_branch = file_ct09_branch
            elif file_members != expected_members:
                raise ValueError(
                    f"PDF member fields in {file_name} do not match the first "
                    "input file."
                )
            elif file_ct09_branch != expected_ct09_branch:
                raise ValueError(
                    f"CT09MCS branch alias in {file_name} does not match the "
                    "first input file."
                )
    return expected_members, expected_ct09_branch


def initialize_histograms(pdf_members):
    """Create general histograms and compact PDF-member accumulators.

    Args:
        pdf_members (dict[str, list[str]]): Member names by PDF family.

    Returns:
        tuple[dict, dict, bh.Histogram]: General histograms, PDF member-by-bin
        arrays, and the raw CT09MCS histogram.
    """

    general_histograms = {
        "rough": make_weight_histogram(bh.axis.Regular(8, 0, 200)),
        "fine": make_weight_histogram(bh.axis.Regular(50, 20, 306)),
        "nominal": make_weight_histogram(bh.axis.Variable(PDF_BINS)),
        "born_inclusive": make_weight_histogram(bh.axis.Regular(50, 20, 306)),
        "bare_inclusive": make_weight_histogram(bh.axis.Regular(50, 20, 306)),
    }
    member_accumulators = at.initialize_pdf_member_accumulators(
        pdf_members,
        PDF_BINS,
    )
    ct09_histogram = make_weight_histogram(bh.axis.Variable(PDF_BINS))
    return general_histograms, member_accumulators, ct09_histogram


def accumulate_weighted_bins(values, weights, edges):
    """Accumulate weighted values into regular and flow bins.

    Args:
        values (np.ndarray): Values to bin.
        weights (np.ndarray): Per-value weights.
        edges (np.ndarray): Regular-bin edges.

    Returns:
        np.ndarray: Weighted sums ordered as underflow, regular bins, and
        overflow.
    """

    return at.accumulate_weighted_bins(values, weights, edges)


def histogram_from_flow_values(axis, values, variances=None):
    """Create a weighted histogram from arrays including flow bins.

    Args:
        axis (bh.axis.Axis): Histogram axis.
        values (np.ndarray): Bin values including underflow and overflow.
        variances (np.ndarray | None): Optional bin variances including flow.

    Returns:
        bh.Histogram: Populated weighted histogram.

    Raises:
        ValueError: If an input array does not match the histogram shape.
    """

    return at.histogram_from_flow_values(axis, values, variances)


def fill_histograms(
    file_names,
    scale_factor,
    general_histograms,
    member_accumulators,
    ct09_histogram,
    ct09_branch,
    debug,
):
    """Fill general histograms and compact PDF-member accumulators.

    Args:
        file_names (list[str]): Input ROOT paths.
        scale_factor (float): Constant ``--cross-section`` weight.
        general_histograms (dict[str, bh.Histogram]): Nominal and inclusive
            histograms to fill.
        member_accumulators (dict): PDF member-by-bin arrays to fill.
        ct09_histogram (bh.Histogram): Raw CT09MCS weighted histogram.
        ct09_branch (str): Resolved CT09MCS ROOT branch.
        debug (bool): Stop after the first ROOT chunk when true.

    Returns:
        tuple[int, int]: Total input events and selected events.
    """

    total_events = 0
    selected_events = 0
    tree_iterator = uproot.iterate(
        [f"{file_name}:Tree" for file_name in file_names],
        step_size=45000,
    )
    for tree in tree_iterator:
        bare_dilepton, selection_mask = at.build_ww_selected_bare_dileptons(tree)
        selected_mass = bare_dilepton.m[selection_mask] / GeV
        born_inclusive = at.build_ww_inclusive_dilepton(tree, "Born")
        bare_inclusive = at.build_ww_inclusive_dilepton(tree, "Bare")

        general_histograms["rough"].fill(selected_mass, weight=scale_factor)
        general_histograms["fine"].fill(selected_mass, weight=scale_factor)
        general_histograms["nominal"].fill(selected_mass, weight=scale_factor)
        ct09_histogram.fill(
            selected_mass,
            weight=tree[ct09_branch][selection_mask] * scale_factor,
        )
        general_histograms["born_inclusive"].fill(
            born_inclusive.m / GeV,
            weight=scale_factor,
        )
        general_histograms["bare_inclusive"].fill(
            bare_inclusive.m / GeV,
            weight=scale_factor,
        )

        selected_mass_values = ak.to_numpy(selected_mass)
        pdf_edges = np.asarray(PDF_BINS, dtype=float)
        for family, settings in PDF_FAMILIES.items():
            pdf_record = tree[settings["branch"]]
            accumulator = member_accumulators[family]
            if set(pdf_record.fields) != set(accumulator["members"]):
                raise ValueError(f"PDF member fields changed within family {family}.")
            for member_index, member in enumerate(accumulator["members"]):
                member_weights = ak.to_numpy(pdf_record[member][selection_mask])
                selected_weights = member_weights * scale_factor
                accumulator["sumw"][member_index] += accumulate_weighted_bins(
                    selected_mass_values,
                    selected_weights,
                    pdf_edges,
                )
                if member_index == 0:
                    accumulator["central_profile"].fill(
                        selected_mass_values,
                        sample=member_weights,
                    )
                    accumulator["central_sumw2"] += accumulate_weighted_bins(
                        selected_mass_values,
                        np.square(selected_weights),
                        pdf_edges,
                    )

        total_events += len(tree)
        selected_events += int(ak.sum(selection_mask))
        if debug:
            break
    return total_events, selected_events


def calculate_pdf_results(member_accumulators, general_histogram, ct09_histogram):
    """Normalize and calculate family-level PDF and statistical results.

    Args:
        member_accumulators (dict): Filled PDF member-by-bin arrays.
        general_histogram (bh.Histogram): General constant-weight spectrum in
            PDF binning.
        ct09_histogram (bh.Histogram): Raw CT09MCS weighted spectrum.

    Returns:
        tuple[dict, bh.Histogram, tuple[float, float, float]]: Family results,
        normalized CT09MCS spectrum, and the normalized PDF4LHC21 integrated
        interval.
    """

    general_view = general_histogram.view(flow=True)
    ct09_view = ct09_histogram.view(flow=True)
    normalization_factor = at.calc_pdf_histogram_normalization_factor(
        ct09_histogram,
        general_histogram,
    )
    results = {}
    pdf4lhc21_cross_section = None
    for family, settings in PDF_FAMILIES.items():
        accumulator = member_accumulators[family]
        member_values = accumulator["sumw"]
        if settings["method"] == "ordered":
            raw_band_values = at.calc_pdf_mc_envelope_values(member_values)
        elif settings["method"] == "replica_stddev":
            raw_band_values = at.calc_pdf_mc_stddev_values(member_values)
        elif settings["method"] == "asymmetric_hessian":
            raw_band_values = at.calc_pdf_asymmetric_hessian_values(
                member_values,
                confidence_scale=settings["confidence_scale"],
            )
        else:
            raise ValueError(f"Unsupported PDF uncertainty method for {family}.")

        normalized_band_values = at.normalize_pdf_band_values(
            raw_band_values[0],
            raw_band_values[1],
            raw_band_values[2],
            normalization_factor,
        )
        band = tuple(
            histogram_from_flow_values(
                bh.axis.Variable(PDF_BINS),
                values,
            )
            for values in normalized_band_values
        )
        statistical_values, statistical_variances = (
            at.calc_uncorrelated_pdf_normalization(
                member_values[0],
                accumulator["central_sumw2"],
                ct09_view.value,
                ct09_view.variance,
                general_view.value,
                general_view.variance,
            )
        )
        statistical_histogram = histogram_from_flow_values(
            bh.axis.Variable(PDF_BINS),
            statistical_values,
            statistical_variances,
        )
        results[family] = {
            "band": band,
            "ratio": at.calc_pdf_ratio_hists(*band),
            "central_member_raw": histogram_from_flow_values(
                bh.axis.Variable(PDF_BINS),
                member_values[0],
                accumulator["central_sumw2"],
            ),
            "central_member_profile": at.profile_to_weight_histogram(
                accumulator["central_profile"]
            ),
            "statistical": statistical_histogram,
        }
        if family == "PDF4LHC21":
            reweight_values, reweight_variances = (
                at.calc_uncorrelated_ratio_values(
                    member_values[0],
                    accumulator["central_sumw2"],
                    ct09_view.value,
                    ct09_view.variance,
                )
            )
            results[family]["ct09_reweight"] = histogram_from_flow_values(
                bh.axis.Variable(PDF_BINS),
                reweight_values,
                reweight_variances,
            )
            normalized_member_values = member_values * normalization_factor
            pdf4lhc21_cross_section = (
                at.calc_pdf_mc_cross_section_interval_values(
                    normalized_member_values
                )
            )

    ct09_central = general_histogram.copy()
    return results, ct09_central, pdf4lhc21_cross_section


def step_values(values):
    """Extend binned values for Matplotlib post-step filled bands.

    Args:
        values (np.ndarray): One value per histogram bin.

    Returns:
        np.ndarray: Values with the final bin repeated once.
    """

    return at.step_values(values)


def statistical_marker_centers(histogram):
    """Return statistical marker positions, adjusting the final nominal bin.

    The last nominal bin spans 200--2000 GeV, whose geometric center lies
    outside the 0--300 GeV plot range. Its marker is therefore displayed at
    250 GeV without changing the bin contents or uncertainty.

    Args:
        histogram (bh.Histogram): Histogram whose marker positions are needed.

    Returns:
        np.ndarray: Marker positions for the regular bins.
    """

    return at.statistical_marker_centers(
        histogram,
        nominal_bins=PDF_BINS,
        last_x=NOMINAL_STATISTICAL_LAST_X,
    )


def integrated_value_and_statistical_uncertainty(histogram):
    """Integrate a weighted histogram and combine bin errors independently.

    Args:
        histogram (bh.Histogram): Weighted histogram to integrate, including
            its flow bins.

    Returns:
        tuple[float, float]: Integrated value and statistical uncertainty.
    """

    return at.integrated_value_and_statistical_uncertainty(histogram)


def plot_central_comparison(pdf_results, ct09_histogram, output_path):
    """Plot CT09MCS and central spectra for all PDF families.

    Args:
        pdf_results (dict): Calculated PDF confidence bands.
        ct09_histogram (bh.Histogram): Normalized CT09MCS spectrum.
        output_path (str): Destination PNG path.
    """

    fig, axis = plt.subplots()
    pdf4lhc21 = pdf_results["PDF4LHC21"]["band"]
    pdf4lhc21_settings = PDF_FAMILIES["PDF4LHC21"]
    axis.fill_between(
        pdf4lhc21[0].axes[0].edges,
        step_values(pdf4lhc21[1].view().value),
        step_values(pdf4lhc21[2].view().value),
        step="post",
        color=pdf4lhc21_settings["color"],
        alpha=0.25,
        label="PDF4LHC21 68% CL ordered interval",
    )
    axis.stairs(
        ct09_histogram.view().value,
        ct09_histogram.axes[0].edges,
        label="CT09MCS",
        color="black",
        linewidth=2,
    )
    for family, settings in PDF_FAMILIES.items():
        central_histogram = pdf_results[family]["band"][0]
        axis.stairs(
            central_histogram.view().value,
            central_histogram.axes[0].edges,
            label=settings["label"],
            color=settings["color"],
        )
    axis.set_xlim(0, at.DILEPTON_MASS_PLOT_MAX)
    axis.set_xlabel(r"$m_{e\mu}$ [GeV]")
    axis.set_ylabel(CROSS_SECTION_Y_LABEL)
    axis.legend(fontsize=LEGEND_FONT_SIZE)
    fig.tight_layout()
    fig.savefig(output_path)
    plt.close(fig)


def plot_pdf_family(family, pdf_results, output_folder):
    """Plot one PDF spectrum and its relative 68% CL interval.

    Args:
        family (str): PDF-family token from ``PDF_FAMILIES``.
        pdf_results (dict): Calculated PDF confidence bands.
        output_folder (str): Destination figure folder.
    """

    settings = PDF_FAMILIES[family]
    central, lower, upper = pdf_results[family]["band"]
    statistical = pdf_results[family]["statistical"]
    edges = central.axes[0].edges
    centers = statistical_marker_centers(central)

    fig, axis = plt.subplots()
    axis.stairs(
        central.view().value,
        edges,
        label=settings["label"],
        color=settings["color"],
        linewidth=2,
    )
    axis.fill_between(
        edges,
        step_values(lower.view().value),
        step_values(upper.view().value),
        step="post",
        color=settings["color"],
        alpha=0.25,
        label=settings["method_label"],
    )
    axis.errorbar(
        centers,
        statistical.view().value,
        yerr=np.sqrt(statistical.view().variance),
        fmt="none",
        color=settings["color"],
        capsize=3,
        label="Statistical uncertainty",
    )
    axis.set_xlim(0, at.DILEPTON_MASS_PLOT_MAX)
    axis.set_xlabel(r"$m_{e\mu}$ [GeV]")
    axis.set_ylabel(CROSS_SECTION_Y_LABEL)
    axis.legend(fontsize=LEGEND_FONT_SIZE)
    fig.tight_layout()
    fig.savefig(os.path.join(output_folder, f"DiLeptonMassPDFVariations_{family}.png"))
    plt.close(fig)

    lower_ratio, central_ratio, upper_ratio = pdf_results[family]["ratio"]
    populated_bins = central.view().value != 0
    lower_values = np.where(populated_bins, lower_ratio.view().value, np.nan)
    central_values = np.where(populated_bins, central_ratio.view().value, np.nan)
    upper_values = np.where(populated_bins, upper_ratio.view().value, np.nan)

    fig, axis = plt.subplots()
    axis.axhline(1.0, color="black", linewidth=1, label="Central value")
    axis.stairs(central_values, edges, color=settings["color"], linewidth=2)
    axis.fill_between(
        edges,
        step_values(lower_values),
        step_values(upper_values),
        step="post",
        color=settings["color"],
        alpha=0.25,
        label=settings["method_label"],
    )
    axis.set_xlim(0, at.DILEPTON_MASS_PLOT_MAX)
    axis.set_ylim(
        *at.centered_ratio_limits(
            lower_values,
            central_values,
            upper_values,
        )
    )
    axis.set_xlabel(r"$m_{e\mu}$ [GeV]")
    axis.set_ylabel(f"Variation / {settings['label']} central")
    axis.legend(fontsize=LEGEND_FONT_SIZE)
    fig.tight_layout()
    fig.savefig(
        os.path.join(
            output_folder,
            f"DiLeptonMassPDFVariations_Ratio_{family}.png",
        )
    )
    plt.close(fig)


def plot_general_histogram(histogram, output_path):
    """Plot a general constant-weight dilepton-mass spectrum.

    Args:
        histogram (bh.Histogram): General spectrum with statistical variance.
        output_path (str): Destination PNG path.
    """

    fig, axis = plt.subplots()
    axis.stairs(
        histogram.view().value,
        histogram.axes[0].edges,
        color="black",
        linewidth=2,
    )
    axis.errorbar(
        statistical_marker_centers(histogram),
        histogram.view().value,
        yerr=np.sqrt(histogram.view().variance),
        fmt="none",
        color="black",
        capsize=3,
        label="Statistical uncertainty",
    )
    axis.set_xlim(histogram.axes[0].edges[0], at.DILEPTON_MASS_PLOT_MAX)
    axis.set_xlabel(r"$m_{e\mu}$ [GeV]")
    axis.set_ylabel(CROSS_SECTION_Y_LABEL)
    axis.legend(fontsize=LEGEND_FONT_SIZE)
    fig.tight_layout()
    fig.savefig(output_path)
    plt.close(fig)


def plot_pdf_reweight_histogram(histogram, output_path):
    """Plot the PDF4LHC21-over-CT09MCS reweight factor.

    Args:
        histogram (bh.Histogram): Central reweight ratio with statistical
            variance.
        output_path (str): Destination PNG path.
    """

    values = histogram.view().value
    standard_deviation = np.sqrt(histogram.view().variance)
    populated_bins = (values != 0) | (standard_deviation != 0)
    visible_values = np.where(populated_bins, values, np.nan)
    visible_lower = np.where(
        populated_bins,
        values - standard_deviation,
        np.nan,
    )
    visible_upper = np.where(
        populated_bins,
        values + standard_deviation,
        np.nan,
    )
    fig, axis = plt.subplots()
    axis.stairs(
        visible_values,
        histogram.axes[0].edges,
        label="PDF4LHC21 / CT09MCS",
        color="purple",
        linewidth=2,
    )
    axis.errorbar(
        statistical_marker_centers(histogram),
        visible_values,
        yerr=standard_deviation,
        fmt="none",
        color="purple",
        capsize=3,
        label="Statistical uncertainty",
    )
    axis.set_xlim(0, at.DILEPTON_MASS_PLOT_MAX)
    axis.set_ylim(
        *at.centered_ratio_limits(
            visible_lower,
            visible_values,
            visible_upper,
        )
    )
    axis.set_xlabel(r"$m_{e\mu}$ [GeV]")
    axis.set_ylabel("PDF reweight factor")
    axis.legend(fontsize=LEGEND_FONT_SIZE)
    fig.tight_layout()
    fig.savefig(output_path)
    plt.close(fig)


def plot_ct09_histogram(histogram, output_path):
    """Plot the normalized CT09MCS reference spectrum.

    Args:
        histogram (bh.Histogram): Normalized CT09MCS spectrum.
        output_path (str): Destination PNG path.
    """

    fig, axis = plt.subplots()
    axis.stairs(
        histogram.view().value,
        histogram.axes[0].edges,
        label="CT09MCS",
        color="black",
        linewidth=2,
    )
    axis.errorbar(
        statistical_marker_centers(histogram),
        histogram.view().value,
        yerr=np.sqrt(histogram.view().variance),
        fmt="none",
        color="black",
        capsize=3,
        label="Statistical uncertainty",
    )
    axis.set_xlim(0, at.DILEPTON_MASS_PLOT_MAX)
    axis.set_xlabel(r"$m_{e\mu}$ [GeV]")
    axis.set_ylabel(CROSS_SECTION_Y_LABEL)
    axis.legend(fontsize=LEGEND_FONT_SIZE)
    fig.tight_layout()
    fig.savefig(output_path)
    plt.close(fig)


def plot_born_bare_comparison(born_histogram, bare_histogram, output_path):
    """Plot inclusive Born and Bare dilepton masses with a ratio panel.

    Args:
        born_histogram (bh.Histogram): Inclusive Born-level mass histogram.
        bare_histogram (bh.Histogram): Inclusive Bare-level mass histogram.
        output_path (str): Destination PNG path.
    """

    edges = born_histogram.axes[0].edges
    born_values = born_histogram.view().value
    bare_values = bare_histogram.view().value
    bare_to_born = np.divide(
        bare_values,
        born_values,
        out=np.full_like(bare_values, np.nan, dtype=float),
        where=born_values != 0,
    )

    fig, (spectrum_axis, ratio_axis) = plt.subplots(
        2,
        1,
        sharex=True,
        constrained_layout=True,
        gridspec_kw={"height_ratios": [3, 1]},
    )
    spectrum_axis.stairs(born_values, edges, label="Born leptons", color="black")
    spectrum_axis.stairs(bare_values, edges, label="Bare leptons", color="teal")
    spectrum_axis.set_ylabel(CROSS_SECTION_Y_LABEL)
    spectrum_axis.legend(fontsize=LEGEND_FONT_SIZE)

    ratio_axis.axhline(1.0, color="black", linewidth=1)
    ratio_axis.stairs(bare_to_born, edges, color="teal")
    ratio_axis.set_xlabel(r"$m_{\ell\ell}$ [GeV]")
    ratio_axis.set_ylabel("Bare / Born")
    ratio_axis.set_ylim(0.5, 1.5)
    ratio_axis.yaxis.set_major_locator(MaxNLocator(nbins=4, prune="upper"))
    spectrum_axis.set_xlim(20, at.DILEPTON_MASS_PLOT_MAX)
    fig.savefig(output_path)
    plt.close(fig)


def build_output_histograms(
    general_histograms,
    pdf_results,
    ct09_raw_histogram,
    ct09_central_histogram,
):
    """Create the public histogram mapping for ROOT and pickle outputs.

    Args:
        general_histograms (dict[str, bh.Histogram]): Nominal and inclusive
            histograms.
        pdf_results (dict): Calculated PDF confidence bands and ratios.
        ct09_raw_histogram (bh.Histogram): Raw CT09MCS weighted spectrum.
        ct09_central_histogram (bh.Histogram): Normalized CT09MCS spectrum.

    Returns:
        dict[str, bh.Histogram]: Public output name to histogram mapping.
    """

    output_histograms = {
        "DiLeptonMassRough": general_histograms["rough"],
        "DileptonMassFine": general_histograms["fine"],
        "DileptonKFactorFine": general_histograms["nominal"],
        "OS__NormalID_DiLeptonMassSystematics_": general_histograms["nominal"],
        "DiLeptonMass_BornInclusive": general_histograms["born_inclusive"],
        "DiLeptonMass_BareInclusive": general_histograms["bare_inclusive"],
        "DiLeptonMassGeneralNominal": general_histograms["nominal"],
        "DiLeptonMass_CT09MCS_RawWeight": ct09_raw_histogram,
        "DiLeptonMass_CT09MCS_Central": ct09_central_histogram,
        "PDFReweight_PDF4LHC21OverCT09MCS": (
            pdf_results["PDF4LHC21"]["ct09_reweight"]
        ),
    }
    for family in PDF_FAMILIES:
        central, lower, upper = pdf_results[family]["band"]
        lower_ratio, central_ratio, upper_ratio = pdf_results[family]["ratio"]
        output_histograms.update(
            {
                f"DiLeptonMass_{family}_Central": central,
                f"DiLeptonMass_{family}_Lower68CL": lower,
                f"DiLeptonMass_{family}_Upper68CL": upper,
                f"DiLeptonMass_{family}_Statistical": (
                    pdf_results[family]["statistical"]
                ),
                f"DiLeptonMass_{family}_CentralMemberRawWeight": (
                    pdf_results[family]["central_member_raw"]
                ),
                f"DiLeptonMass_{family}_CentralMemberWeightProfile": (
                    pdf_results[family]["central_member_profile"]
                ),
                f"PDFRatio_{family}_Central": central_ratio,
                f"PDFRatio_{family}_Lower68CL": lower_ratio,
                f"PDFRatio_{family}_Upper68CL": upper_ratio,
            }
        )
    return output_histograms


def save_outputs(output_name, output_histograms):
    """Write ROOT and pickle histogram outputs.

    Args:
        output_name (str): Base name for output files.
        output_histograms (dict[str, bh.Histogram]): Histograms to write.

    Returns:
        tuple[str, str]: ROOT and pickle output paths.
    """

    return at.save_histogram_outputs(output_name, output_histograms)


def main():
    """Run the WW PDF-reweight analysis from command-line arguments."""

    parser = at.Parser(sys.argv[1:])
    args = parser.args
    file_names = [input_file.name for input_file in args.input_files]
    scale_factor = 1.0 if args.cross_section is False else args.cross_section

    pdf_members, ct09_branch = inspect_pdf_schema(file_names)
    general_histograms, member_accumulators, ct09_raw_histogram = (
        initialize_histograms(pdf_members)
    )
    total_events, selected_events = fill_histograms(
        file_names,
        scale_factor,
        general_histograms,
        member_accumulators,
        ct09_raw_histogram,
        ct09_branch,
        args.debug,
    )
    pdf_results, ct09_central_histogram, pdf4lhc21_cross_section = (
        calculate_pdf_results(
            member_accumulators,
            general_histograms["nominal"],
            ct09_raw_histogram,
        )
    )

    figure_folder = at.create_folder_path(args.output, args.testing)
    plot_central_comparison(
        pdf_results,
        ct09_central_histogram,
        os.path.join(figure_folder, "DiLeptonMassPDFCentralComparison.png"),
    )
    for family in PDF_FAMILIES:
        plot_pdf_family(family, pdf_results, figure_folder)
        settings = PDF_FAMILIES[family]
        at.plot_pdf_central_member(
            pdf_results[family]["central_member_raw"],
            settings["label"],
            settings["color"],
            os.path.join(
                figure_folder,
                f"DiLeptonMassPDFCentralMemberRawWeight_{family}.png",
            ),
            PDF_BINS,
        )
        at.plot_pdf_central_member_profile(
            pdf_results[family]["central_member_profile"],
            settings["label"],
            settings["color"],
            os.path.join(
                figure_folder,
                f"DiLeptonMassPDFCentralMemberWeightProfile_{family}.png",
            ),
            PDF_BINS,
        )
    plot_born_bare_comparison(
        general_histograms["born_inclusive"],
        general_histograms["bare_inclusive"],
        os.path.join(figure_folder, "DiLeptonMass_BornVsBare.png"),
    )
    plot_general_histogram(
        general_histograms["rough"],
        os.path.join(figure_folder, "DiLeptonMassGeneralRough.png"),
    )
    plot_general_histogram(
        general_histograms["fine"],
        os.path.join(figure_folder, "DiLeptonMassGeneralFine.png"),
    )
    plot_general_histogram(
        general_histograms["nominal"],
        os.path.join(figure_folder, "DiLeptonMassGeneralNominal.png"),
    )
    plot_ct09_histogram(
        ct09_central_histogram,
        os.path.join(figure_folder, "DiLeptonMassPDFVariations_CT09MCS.png"),
    )
    plot_pdf_reweight_histogram(
        pdf_results["PDF4LHC21"]["ct09_reweight"],
        os.path.join(
            figure_folder,
            "PDFReweight_PDF4LHC21OverCT09MCS.png",
        ),
    )

    output_histograms = build_output_histograms(
        general_histograms,
        pdf_results,
        ct09_raw_histogram,
        ct09_central_histogram,
    )
    root_path, pickle_path = save_outputs(args.output, output_histograms)
    pdf4lhc21_central, pdf4lhc21_lower, pdf4lhc21_upper = (
        pdf4lhc21_cross_section
    )
    _, pdf4lhc21_statistical_uncertainty = (
        integrated_value_and_statistical_uncertainty(
            pdf_results["PDF4LHC21"]["statistical"]
        )
    )
    ct09_cross_section, _ = integrated_value_and_statistical_uncertainty(
        ct09_central_histogram
    )

    print(f"Input events: {total_events}")
    print(f"Selected events: {selected_events}")
    print(f"Constant cross-section weight: {scale_factor}")
    for family in PDF_FAMILIES:
        central = pdf_results[family]["band"][0]
        print(f"{family} central weighted yield: {central.sum(flow=True).value}")
    print(
        "PDF4LHC21 normalized cross-section central value: "
        f"{pdf4lhc21_central} +/- {pdf4lhc21_statistical_uncertainty} fb "
        "(statistical)"
    )
    print(
        "PDF4LHC21 68% CL cross-section lower bound: "
        f"{pdf4lhc21_lower} fb"
    )
    print(
        "PDF4LHC21 68% CL cross-section upper bound: "
        f"{pdf4lhc21_upper} fb"
    )
    print(f"CT09MCS normalized cross-section: {ct09_cross_section} fb")
    print(f"Figures: {figure_folder}")
    print(f"ROOT output: {root_path}")
    print(f"Pickle output: {pickle_path}")
    print(
        "Run with: conda run -n hep python "
        "analysis_pdfreweight_WW_MG5_NLO.py INPUT.root -p -o OUTPUT_NAME"
    )


if __name__ == "__main__":
    main()
