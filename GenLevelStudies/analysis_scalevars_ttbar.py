"""Analyze Bare-selected ttbar masses and NLO seven-point scale variations.

Example:
    conda run -n hep python GenLevelStudies/analysis_scalevars_ttbar.py \
        input_ttbar_NLO.root -c 1.0 -p -o ttbar_NLO_Scale
"""

import os
import sys

import awkward as ak
import uproot
from hepunits.units import GeV

import AnalysisTools as at


def fill_histograms(
    file_names,
    cross_section_weight,
    general,
    scale_histograms,
    pdf4lhc21_histogram,
    reference_histogram,
    reference_branch,
    debug=False,
):
    """Fill selected ttbar scale, PDF, reference, and comparison spectra.

    Args:
        file_names: Input ROOT paths.
        cross_section_weight: Constant per-event normalization.
        general: Common selected dilepton histograms.
        scale_histograms: Raw seven-point scale histograms by field.
        pdf4lhc21_histogram: Raw PDF4LHC21 member-zero histogram.
        reference_histogram: Raw CT09MCS histogram.
        reference_branch: Resolved CT09MCS branch name.
        debug: Stop after the first input chunk when true.

    Returns:
        Total and selected event counts.
    """

    total_events = 0
    selected_events = 0
    for tree in uproot.iterate(
        [f"{file_name}:Tree" for file_name in file_names],
        step_size=45000,
    ):
        born_dilepton, bare_dilepton, selection = at.build_selected_dileptons(
            tree
        )
        born_mass = born_dilepton.m[selection] / GeV
        bare_mass = bare_dilepton.m[selection] / GeV
        at.fill_selected_dilepton_histograms(
            general,
            born_mass,
            bare_mass,
            cross_section_weight,
        )
        scale_record = tree[at.NLO_SCALE_BRANCH]
        missing = set(scale_histograms) - set(scale_record.fields)
        if missing:
            raise ValueError(
                f"Scale fields changed within the input: {sorted(missing)}"
            )
        for field, histogram in scale_histograms.items():
            histogram.fill(
                bare_mass,
                weight=scale_record[field][selection] * cross_section_weight,
            )
        pdf4lhc21_histogram.fill(
            bare_mass,
            weight=(
                tree[at.NLO_PDF4LHC21_BRANCH][
                    at.NLO_PDF4LHC21_CENTRAL_MEMBER
                ][selection]
                * cross_section_weight
            ),
        )
        reference_histogram.fill(
            bare_mass,
            weight=tree[reference_branch][selection] * cross_section_weight,
        )
        total_events += len(tree)
        selected_events += int(ak.sum(selection))
        if debug:
            break
    return total_events, selected_events


def main():
    """Run the ttbar NLO seven-point scale workflow."""

    args = at.Parser(sys.argv[1:]).args
    file_names = [input_file.name for input_file in args.input_files]
    cross_section_weight = (
        1.0 if args.cross_section is False else args.cross_section
    )
    scale_fields, central_index, reference_branch = at.inspect_nlo_scale_schema(
        file_names
    )
    general, scale_histograms, pdf4lhc21, reference = (
        at.initialize_nlo_scale_histograms(scale_fields)
    )
    total_events, selected_events = fill_histograms(
        file_names,
        cross_section_weight,
        general,
        scale_histograms,
        pdf4lhc21,
        reference,
        reference_branch,
        debug=args.debug,
    )
    results, coherent_interval = at.calculate_nlo_scale_results(
        general["nominal"],
        scale_histograms,
        scale_fields,
        central_index,
        pdf4lhc21,
        reference,
    )

    figure_folder = at.create_folder_path(args.output, args.testing)
    for name in ("rough", "fine", "nominal"):
        at.plot_dilepton_histogram(
            general[name],
            os.path.join(
                figure_folder,
                f"DiLeptonMassGeneral{name.capitalize()}.png",
            ),
        )
    at.plot_selected_born_bare(
        general["born_selected"],
        general["bare_selected"],
        os.path.join(figure_folder, "DiLeptonMass_BornVsBare.png"),
    )
    at.plot_nlo_scale_variations(
        results,
        os.path.join(figure_folder, "DiLeptonMassScaleVariations.png"),
        os.path.join(
            figure_folder,
            "DiLeptonMassScaleVariations_Ratio.png",
        ),
    )

    output = at.build_nlo_scale_output_histograms(general, results)
    root_path, pickle_path = at.save_histogram_outputs(args.output, output)
    central, lower, upper = coherent_interval
    _, statistical = at.integrated_value_and_statistical_uncertainty(
        results["statistical"]
    )
    print(f"Input events: {total_events}")
    print(f"Selected events: {selected_events}")
    print(f"Constant cross-section weight: {cross_section_weight}")
    print(
        "PDF4LHC21-scaled central cross section: "
        f"{central} +/- {statistical} fb (statistical)"
    )
    print(f"Coherent seven-point lower bound: {lower} fb")
    print(f"Coherent seven-point upper bound: {upper} fb")
    print(f"Figures: {figure_folder}")
    print(f"ROOT output: {root_path}")
    print(f"Pickle output: {pickle_path}")
    print(
        "Run with: conda run -n hep python "
        "GenLevelStudies/analysis_scalevars_ttbar.py INPUT.root "
        "-c WEIGHT -p -o OUTPUT_NAME"
    )


if __name__ == "__main__":
    main()
