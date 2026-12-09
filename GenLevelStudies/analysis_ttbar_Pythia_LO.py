"""Histogram Bare-selected ttbar dilepton masses for an LO denominator.

Example:
    conda run -n hep python GenLevelStudies/analysis_ttbar_Pythia_LO.py \
        input_ttbar_LO.root -c 1.0 -p -o ttbar_LO
"""

import os
import sys

import awkward as ak
import uproot
from hepunits.units import GeV

import AnalysisTools as at


def inspect_schema(file_names):
    """Validate either supported Born/Bare LO branch convention.

    Args:
        file_names: Input ROOT paths.

    Raises:
        KeyError: An input lacks the tree or a required particle branch.
    """

    for file_name in file_names:
        with uproot.open(file_name) as root_file:
            if "Tree" not in root_file:
                raise KeyError(f"ROOT file has no 'Tree': {file_name}")
            branches = root_file["Tree"].keys(recursive=False)
            try:
                at.resolve_dilepton_branch_map(
                    branches,
                    at.TTBAR_LO_DILEPTON_BRANCH_SCHEMAS,
                )
            except KeyError as error:
                raise KeyError(f"Invalid LO particle schema in {file_name}: {error}")


def fill_histograms(file_names, cross_section_weight, general, debug=False):
    """Fill the constant-weight LO denominator and selected comparisons.

    Args:
        file_names: Input ROOT paths.
        cross_section_weight: Constant per-event normalization.
        general: Common histogram mapping from ``AnalysisTools``.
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
        branch_map = at.resolve_dilepton_branch_map(
            tree.fields,
            at.TTBAR_LO_DILEPTON_BRANCH_SCHEMAS,
        )
        born_dilepton, bare_dilepton, selection = at.build_selected_dileptons(
            tree,
            branch_map,
        )
        at.fill_selected_dilepton_histograms(
            general,
            born_dilepton.m[selection] / GeV,
            bare_dilepton.m[selection] / GeV,
            cross_section_weight,
        )
        total_events += len(tree)
        selected_events += int(ak.sum(selection))
        if debug:
            break
    return total_events, selected_events


def main():
    """Run the constant-weight ttbar LO histogramming workflow."""

    args = at.Parser(sys.argv[1:]).args
    file_names = [input_file.name for input_file in args.input_files]
    cross_section_weight = (
        1.0 if args.cross_section is False else args.cross_section
    )
    inspect_schema(file_names)
    general = at.initialize_dilepton_histograms()
    total_events, selected_events = fill_histograms(
        file_names,
        cross_section_weight,
        general,
        debug=args.debug,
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

    output = at.build_ttbar_lo_output_histograms(general)
    root_path, pickle_path = at.save_histogram_outputs(args.output, output)
    fiducial_cross_section = selected_events * cross_section_weight
    print(f"Input events: {total_events}")
    print(f"Selected events: {selected_events}")
    print(f"Constant cross-section weight: {cross_section_weight}")
    print(f"Fiducial cross section: {fiducial_cross_section} fb")
    print(f"Figures: {figure_folder}")
    print(f"ROOT output: {root_path}")
    print(f"Pickle output: {pickle_path}")
    print(
        "Run with: conda run -n hep python "
        "GenLevelStudies/analysis_ttbar_Pythia_LO.py INPUT.root "
        "-c WEIGHT -p -o OUTPUT_NAME"
    )


if __name__ == "__main__":
    main()
