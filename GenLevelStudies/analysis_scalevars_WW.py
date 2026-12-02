"""Analyze WW dilepton masses and seven-point scale variations.

Selected spectra use Bare leptons and the forward e-mu fiducial selection.
The scale predictions are normalized bin-by-bin as

    (scale member / central scale) * (PDF4LHC21 / CT09MCS) * general.

The Born-versus-Bare comparison is inclusive and deliberately receives no
event selection.

Example:
    conda run -n hep python analysis_scalevars_WW.py \
        ../.agents/skills/analysis/assets/ex_WW.root -p -o Ex_WW_Scale_Test
"""

import os
import pickle
import re
import sys

import awkward as ak
import boost_histogram as bh
import matplotlib
import numpy as np
import uproot
from hepunits.units import GeV
from matplotlib.ticker import MaxNLocator

matplotlib.use("AGG")

import AnalysisTools as at

import matplotlib.pyplot as plt


SCALE_BRANCH = "scale_variation_1"
PDF4LHC21_BRANCH = "PDF_variation_PDF4LHC21_mc"
PDF4LHC21_CENTRAL_MEMBER = "PDFMember0"
NOMINAL_BINS = list(np.linspace(0, 100, 4)) + [150, 200, 2000]
SEVEN_POINT_SCALES = (
    (1.0, 1.0),
    (0.5, 0.5),
    (0.5, 1.0),
    (1.0, 0.5),
    (1.0, 2.0),
    (2.0, 1.0),
    (2.0, 2.0),
)
CENTRAL_SCALE_INDEX = 0
LEGEND_FONT_SIZE = 18
NOMINAL_STATISTICAL_LAST_X = 250.0
CROSS_SECTION_Y_LABEL = r"$\sigma$ [fb]"
SCALE_RATIO_Y_HALF_RANGE = 0.2


def make_weight_histogram(axis):
    """Create an empty one-dimensional weighted histogram."""

    return bh.Histogram(axis, storage=bh.storage.Weight())


def parse_lhe_scale_token(token):
    """Parse the scientific-notation token used in scale field names.

    For example, ``0_50000E_00`` maps to 0.5 and ``0_20000E_01`` maps
    to 2.0.
    """

    match = re.match(r"^([+-]?\d+)_(\d+)E_([+-]?\d+)$", token)
    if match is None:
        raise ValueError(f"Unrecognized LHE scale token: {token}")
    integer, fraction, exponent = match.groups()
    mantissa = float(f"{integer}.{fraction}")
    return mantissa * np.power(10.0, int(exponent))


def parse_scale_field_name(field_name):
    """Return ``(muR, muF)`` from an LHE scale-variation field name."""

    match = re.match(r"^dyn_[^_]+_muR_(.+)_muF_(.+)$", field_name)
    if match is None:
        raise ValueError(f"Unrecognized scale-variation field: {field_name}")
    mu_r = parse_lhe_scale_token(match.group(1))
    mu_f = parse_lhe_scale_token(match.group(2))
    return float(mu_r), float(mu_f)


def inspect_scale_schema(file_names):
    """Validate ROOT fields and resolve the seven scale members.

    Returns:
        tuple[list[str], int, str]: Scale fields in ``SEVEN_POINT_SCALES``
        order, the central row index, and the CT09MCS branch alias.
    """

    required_particles = {
        "BornLepton",
        "BornAntiLepton",
        "BareLepton",
        "BareAntiLepton",
    }
    expected_fields = None
    expected_ct09 = None
    for file_name in file_names:
        with uproot.open(file_name) as root_file:
            if "Tree" not in root_file:
                raise KeyError(f"ROOT file has no 'Tree': {file_name}")
            tree = root_file["Tree"]
            branches = set(tree.keys(recursive=False))
            missing_particles = required_particles - branches
            if missing_particles:
                raise KeyError(
                    f"Missing particle branches in {file_name}: "
                    f"{sorted(missing_particles)}"
                )
            for branch in (SCALE_BRANCH, PDF4LHC21_BRANCH):
                if branch not in branches:
                    raise KeyError(f"Missing branch '{branch}' in {file_name}")
            file_ct09 = at.resolve_ct09mcs_weight_branch(branches)

            scale_record = tree.arrays([SCALE_BRANCH], entry_stop=1)[SCALE_BRANCH]
            point_to_field = {}
            for field in scale_record.fields:
                point = parse_scale_field_name(field)
                if point in point_to_field:
                    raise ValueError(
                        f"Duplicate scale point {point} in branch {SCALE_BRANCH}."
                    )
                point_to_field[point] = field
            missing_points = [
                point for point in SEVEN_POINT_SCALES if point not in point_to_field
            ]
            if missing_points:
                raise ValueError(
                    f"Missing required seven-point scale members in {file_name}: "
                    f"{missing_points}"
                )
            file_fields = [point_to_field[point] for point in SEVEN_POINT_SCALES]

            pdf_fields = tree.arrays(
                [PDF4LHC21_BRANCH],
                entry_stop=1,
            )[PDF4LHC21_BRANCH].fields
            if PDF4LHC21_CENTRAL_MEMBER not in pdf_fields:
                raise ValueError(
                    f"{PDF4LHC21_BRANCH} has no {PDF4LHC21_CENTRAL_MEMBER}."
                )

            if expected_fields is None:
                expected_fields = file_fields
                expected_ct09 = file_ct09
            elif file_fields != expected_fields:
                raise ValueError(
                    f"Scale fields in {file_name} do not match the first input."
                )
            elif file_ct09 != expected_ct09:
                raise ValueError(
                    f"CT09MCS alias in {file_name} does not match the first input."
                )
    return expected_fields, CENTRAL_SCALE_INDEX, expected_ct09


def initialize_histograms(scale_fields):
    """Create general, inclusive, and raw reweight histograms."""

    general = {
        "rough": make_weight_histogram(bh.axis.Regular(8, 0, 200)),
        "fine": make_weight_histogram(bh.axis.Regular(50, 20, 306)),
        "nominal": make_weight_histogram(bh.axis.Variable(NOMINAL_BINS)),
        "born_inclusive": make_weight_histogram(bh.axis.Regular(50, 20, 306)),
        "bare_inclusive": make_weight_histogram(bh.axis.Regular(50, 20, 306)),
    }
    scale_histograms = {
        field: make_weight_histogram(bh.axis.Variable(NOMINAL_BINS))
        for field in scale_fields
    }
    pdf4lhc21 = make_weight_histogram(bh.axis.Variable(NOMINAL_BINS))
    ct09 = make_weight_histogram(bh.axis.Variable(NOMINAL_BINS))
    return general, scale_histograms, pdf4lhc21, ct09


def fill_histograms(
    file_names,
    cross_section_weight,
    general,
    scale_histograms,
    pdf4lhc21_histogram,
    ct09_histogram,
    ct09_branch,
    debug,
):
    """Fill selected reweight spectra and inclusive Born/Bare spectra."""

    total_events = 0
    selected_events = 0
    iterator = uproot.iterate(
        [f"{file_name}:Tree" for file_name in file_names],
        step_size=45000,
    )
    for tree in iterator:
        bare_dilepton, selection = at.build_ww_selected_bare_dileptons(tree)
        selected_mass = bare_dilepton.m[selection] / GeV
        born_inclusive = at.build_ww_inclusive_dilepton(tree, "Born")
        bare_inclusive = at.build_ww_inclusive_dilepton(tree, "Bare")

        for histogram_name in ("rough", "fine", "nominal"):
            general[histogram_name].fill(
                selected_mass,
                weight=cross_section_weight,
            )
        general["born_inclusive"].fill(
            born_inclusive.m / GeV,
            weight=cross_section_weight,
        )
        general["bare_inclusive"].fill(
            bare_inclusive.m / GeV,
            weight=cross_section_weight,
        )

        scale_record = tree[SCALE_BRANCH]
        if set(scale_histograms) - set(scale_record.fields):
            raise ValueError("Scale-variation fields changed within the input.")
        for field, histogram in scale_histograms.items():
            histogram.fill(
                selected_mass,
                weight=scale_record[field][selection] * cross_section_weight,
            )
        pdf4lhc21_histogram.fill(
            selected_mass,
            weight=(
                tree[PDF4LHC21_BRANCH][PDF4LHC21_CENTRAL_MEMBER][selection]
                * cross_section_weight
            ),
        )
        ct09_histogram.fill(
            selected_mass,
            weight=tree[ct09_branch][selection] * cross_section_weight,
        )

        total_events += len(tree)
        selected_events += int(ak.sum(selection))
        if debug:
            break
    return total_events, selected_events


def histogram_from_flow_values(axis, values, variances=None):
    """Create a weighted histogram from arrays that include flow bins."""

    histogram = make_weight_histogram(axis)
    histogram_values = np.asarray(values, dtype=float)
    if histogram.view(flow=True).value.shape != histogram_values.shape:
        raise ValueError("Histogram values do not match the requested axis.")
    histogram.view(flow=True).value[...] = histogram_values
    if variances is None:
        histogram.view(flow=True).variance[...] = 0.0
    else:
        histogram_variances = np.asarray(variances, dtype=float)
        if histogram_variances.shape != histogram_values.shape:
            raise ValueError("Histogram variances do not match the values.")
        histogram.view(flow=True).variance[...] = histogram_variances
    return histogram


def calculate_scale_results(
    general_histogram,
    scale_histograms,
    scale_fields,
    central_index,
    pdf4lhc21_histogram,
    ct09_histogram,
):
    """Normalize seven scale members and calculate their envelopes."""

    at.validate_matching_histogram_axes(
        general_histogram,
        pdf4lhc21_histogram,
        ct09_histogram,
        *(scale_histograms[field] for field in scale_fields),
    )
    general_view = general_histogram.view(flow=True)
    pdf_view = pdf4lhc21_histogram.view(flow=True)
    ct09_view = ct09_histogram.view(flow=True)

    pdf_factor = at.calc_pdf_normalization_factor(
        ct09_view.value,
        general_view.value,
    )
    central_values = pdf_view.value * pdf_factor
    statistical_values, statistical_variances = (
        at.calc_uncorrelated_pdf_normalization(
            pdf_view.value,
            pdf_view.variance,
            ct09_view.value,
            ct09_view.variance,
            general_view.value,
            general_view.variance,
        )
    )
    if not np.allclose(central_values, statistical_values):
        raise RuntimeError("Central PDF normalization paths disagree.")

    scale_values = np.stack(
        [scale_histograms[field].view(flow=True).value for field in scale_fields]
    )
    normalized_members = at.calc_ratio_normalized_variations(
        scale_values,
        scale_values[central_index],
        central_values,
    )
    lower_values, upper_values = at.calc_variation_envelope_values(
        normalized_members
    )
    coherent_interval = at.calc_coherent_variation_interval_values(
        normalized_members,
        central_index,
    )

    axis = general_histogram.axes[0]
    results = {
        "central": histogram_from_flow_values(axis, central_values),
        "lower": histogram_from_flow_values(axis, lower_values),
        "upper": histogram_from_flow_values(axis, upper_values),
        "statistical": histogram_from_flow_values(
            axis,
            statistical_values,
            statistical_variances,
        ),
        "normalized_members": normalized_members,
    }
    return results, coherent_interval


def statistical_marker_centers(histogram):
    """Return plotting centers, moving the wide nominal final bin to 250 GeV."""

    centers = np.asarray(histogram.axes[0].centers, dtype=float).copy()
    if np.array_equal(histogram.axes[0].edges, np.asarray(NOMINAL_BINS)):
        centers[-1] = NOMINAL_STATISTICAL_LAST_X
    return centers


def integrated_value_and_statistical_uncertainty(histogram):
    """Integrate all bins and combine stored statistical variances."""

    view = histogram.view(flow=True)
    return float(np.sum(view.value)), float(np.sqrt(np.sum(view.variance)))


def step_values(values):
    """Extend regular-bin values for Matplotlib step-filled bands."""

    values = np.asarray(values, dtype=float)
    return np.append(values, values[-1])


def symmetric_ratio_limits(half_range=SCALE_RATIO_Y_HALF_RANGE):
    """Return fixed ratio limits centered exactly on one.

    Args:
        half_range (float): Distance from one to either y-axis boundary.

    Returns:
        tuple[float, float]: Symmetric lower and upper y-axis limits.

    Raises:
        ValueError: If ``half_range`` is not positive and finite.
    """

    if not np.isfinite(half_range) or half_range <= 0:
        raise ValueError("Scale-ratio y-axis half-range must be positive.")
    return 1.0 - half_range, 1.0 + half_range


def plot_general_histogram(histogram, output_path):
    """Plot a constant-weight general spectrum and statistical errors."""

    fig, axis = plt.subplots()
    axis.stairs(histogram.view().value, histogram.axes[0].edges, color="black")
    axis.errorbar(
        statistical_marker_centers(histogram),
        histogram.view().value,
        yerr=np.sqrt(histogram.view().variance),
        fmt="none",
        color="black",
        capsize=3,
        label="Statistical uncertainty",
    )
    axis.set_xlim(0, 300)
    axis.set_xlabel(r"$m_{e\mu}$ [GeV]")
    axis.set_ylabel(CROSS_SECTION_Y_LABEL)
    axis.legend(fontsize=LEGEND_FONT_SIZE)
    fig.tight_layout()
    fig.savefig(output_path)
    plt.close(fig)


def plot_scale_variations(
    results,
    output_path,
    ratio_half_range=SCALE_RATIO_Y_HALF_RANGE,
):
    """Plot the normalized seven-point spectrum and its ratio envelope."""

    central = results["central"]
    lower = results["lower"]
    upper = results["upper"]
    statistical = results["statistical"]
    edges = central.axes[0].edges
    central_values = central.view().value
    lower_values = lower.view().value
    upper_values = upper.view().value
    lower_ratio = np.divide(
        lower_values,
        central_values,
        out=np.full_like(lower_values, np.nan),
        where=central_values != 0,
    )
    upper_ratio = np.divide(
        upper_values,
        central_values,
        out=np.full_like(upper_values, np.nan),
        where=central_values != 0,
    )

    fig, (spectrum_axis, ratio_axis) = plt.subplots(
        2,
        1,
        sharex=True,
        constrained_layout=True,
        gridspec_kw={"height_ratios": [3, 1]},
    )
    spectrum_axis.fill_between(
        edges,
        step_values(lower_values),
        step_values(upper_values),
        step="post",
        color="purple",
        alpha=0.25,
        label="Seven-point scale envelope",
    )
    spectrum_axis.stairs(
        central_values,
        edges,
        color="purple",
        linewidth=2,
        label="PDF4LHC21 NNLO MC central",
    )
    spectrum_axis.errorbar(
        statistical_marker_centers(statistical),
        statistical.view().value,
        yerr=np.sqrt(statistical.view().variance),
        fmt="none",
        color="black",
        capsize=3,
        label="Statistical uncertainty",
    )
    spectrum_axis.set_ylabel(CROSS_SECTION_Y_LABEL)
    spectrum_axis.legend(fontsize=LEGEND_FONT_SIZE)

    ratio_axis.axhline(1.0, color="black", linewidth=1)
    ratio_axis.fill_between(
        edges,
        step_values(lower_ratio),
        step_values(upper_ratio),
        step="post",
        color="purple",
        alpha=0.25,
    )
    ratio_axis.stairs(lower_ratio, edges, color="purple", linewidth=1)
    ratio_axis.stairs(upper_ratio, edges, color="purple", linewidth=1)
    ratio_axis.set_xlabel(r"$m_{e\mu}$ [GeV]")
    ratio_axis.set_ylabel("Scale / central")
    ratio_axis.set_ylim(*symmetric_ratio_limits(ratio_half_range))
    ratio_axis.yaxis.set_major_locator(MaxNLocator(nbins=4, prune="upper"))
    ratio_axis.set_xlim(0, 300)
    fig.savefig(output_path)
    plt.close(fig)


def plot_born_bare_comparison(born_histogram, bare_histogram, output_path):
    """Plot inclusive Born and Bare masses with a masked Bare/Born ratio."""

    at.validate_matching_histogram_axes(born_histogram, bare_histogram)
    edges = born_histogram.axes[0].edges
    born_values = born_histogram.view().value
    bare_values = bare_histogram.view().value
    ratio = np.divide(
        bare_values,
        born_values,
        out=np.full_like(bare_values, np.nan),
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
    ratio_axis.stairs(ratio, edges, color="teal")
    ratio_axis.set_xlabel(r"$m_{\ell\ell}$ [GeV]")
    ratio_axis.set_ylabel("Bare / Born")
    ratio_axis.set_ylim(0.5, 1.5)
    ratio_axis.yaxis.set_major_locator(MaxNLocator(nbins=4, prune="upper"))
    spectrum_axis.set_xlim(20, 306)
    fig.savefig(output_path)
    plt.close(fig)


def build_output_histograms(general, results):
    """Build the explicit public ROOT and pickle output mapping."""

    return {
        "DiLeptonMassGeneralRough": general["rough"],
        "DiLeptonMassGeneralFine": general["fine"],
        "DiLeptonMassGeneralNominal": general["nominal"],
        "DiLeptonMassScaleCentral": results["central"],
        "DiLeptonMassScaleLowerEnvelope": results["lower"],
        "DiLeptonMassScaleUpperEnvelope": results["upper"],
        "DiLeptonMassScaleStatistical": results["statistical"],
        "DiLeptonMass_BornInclusive": general["born_inclusive"],
        "DiLeptonMass_BareInclusive": general["bare_inclusive"],
        "DileptonKFactorFine": results["central"],
    }


def save_outputs(output_name, output_histograms):
    """Write the public histogram mapping to ROOT and pickle files."""

    output_folder = os.path.join(at.find_WW_path(), "GenLevelStudies", "Histograms")
    os.makedirs(output_folder, exist_ok=True)
    root_path = os.path.join(output_folder, f"{output_name}.root")
    pickle_path = os.path.join(output_folder, f"{output_name}.pkl")
    with uproot.recreate(root_path) as root_file:
        for name, histogram in output_histograms.items():
            root_file[name] = histogram
    with open(pickle_path, "wb") as output_file:
        pickle.dump(
            {name: [histogram] for name, histogram in output_histograms.items()},
            output_file,
        )
    return root_path, pickle_path


def main():
    """Run the WW scale-variation analysis from command-line arguments."""

    parser = at.Parser(sys.argv[1:])
    args = parser.args
    file_names = [input_file.name for input_file in args.input_files]
    cross_section_weight = (
        1.0 if args.cross_section is False else args.cross_section
    )

    scale_fields, central_index, ct09_branch = inspect_scale_schema(file_names)
    general, scale_histograms, pdf4lhc21_histogram, ct09_histogram = (
        initialize_histograms(scale_fields)
    )
    total_events, selected_events = fill_histograms(
        file_names,
        cross_section_weight,
        general,
        scale_histograms,
        pdf4lhc21_histogram,
        ct09_histogram,
        ct09_branch,
        args.debug,
    )
    results, coherent_interval = calculate_scale_results(
        general["nominal"],
        scale_histograms,
        scale_fields,
        central_index,
        pdf4lhc21_histogram,
        ct09_histogram,
    )

    figure_folder = at.create_folder_path(args.output, args.testing)
    plot_general_histogram(
        general["rough"],
        os.path.join(figure_folder, "DiLeptonMassGeneralRough.png"),
    )
    plot_general_histogram(
        general["fine"],
        os.path.join(figure_folder, "DiLeptonMassGeneralFine.png"),
    )
    plot_general_histogram(
        general["nominal"],
        os.path.join(figure_folder, "DiLeptonMassGeneralNominal.png"),
    )
    plot_scale_variations(
        results,
        os.path.join(figure_folder, "DiLeptonMassScaleVariations.png"),
    )
    plot_born_bare_comparison(
        general["born_inclusive"],
        general["bare_inclusive"],
        os.path.join(figure_folder, "DiLeptonMass_BornVsBare.png"),
    )

    output_histograms = build_output_histograms(general, results)
    root_path, pickle_path = save_outputs(args.output, output_histograms)
    central_value, statistical_uncertainty = (
        integrated_value_and_statistical_uncertainty(results["statistical"])
    )
    _, lower_bound, upper_bound = coherent_interval

    print(f"Input events: {total_events}")
    print(f"Selected events: {selected_events}")
    print(f"Constant cross-section weight: {cross_section_weight}")
    print(
        "PDF4LHC21-scaled cross-section central value: "
        f"{central_value} +/- {statistical_uncertainty} fb (statistical)"
    )
    print(f"Seven-point coherent scale lower bound: {lower_bound} fb")
    print(f"Seven-point coherent scale upper bound: {upper_bound} fb")
    print(f"Figures: {figure_folder}")
    print(f"ROOT output: {root_path}")
    print(f"Pickle output: {pickle_path}")


if __name__ == "__main__":
    main()

