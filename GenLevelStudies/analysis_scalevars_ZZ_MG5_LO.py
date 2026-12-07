"""Analyze Bare-selected ZZ cross-Z pairs and LO scale variations.

Example:
    conda run -n hep python \
        GenLevelStudies/analysis_scalevars_ZZ_MG5_LO.py input_ZZ.root \
        -p -o ZZ_Scale
"""

import os
import sys

import awkward as ak
import uproot
from hepunits.units import GeV

import AnalysisTools as at


REQUIRED_PARTICLE_BRANCHES = {
    "BornZ1_lminus",
    "BornZ1_lplus",
    "BornZ2_lminus",
    "BornZ2_lplus",
    "BareZ1_lminus",
    "BareZ1_lplus",
    "BareZ2_lminus",
    "BareZ2_lplus",
}


def build_dilepton_candidates(tree):
    """Build both allowed ZZ cross-Z pairs with Bare-derived selections.

    Args:
        tree: One Awkward chunk from a showered ZZ ROOT tree.

    Returns:
        Two cross-Z candidate dictionaries and their event-level OR mask.
    """

    born_z1minus = at.make_particle_vector(tree["BornZ1_lminus"])
    born_z1plus = at.make_particle_vector(tree["BornZ1_lplus"])
    born_z2minus = at.make_particle_vector(tree["BornZ2_lminus"])
    born_z2plus = at.make_particle_vector(tree["BornZ2_lplus"])
    bare_z1minus = at.make_particle_vector(tree["BareZ1_lminus"])
    bare_z1plus = at.make_particle_vector(tree["BareZ1_lplus"])
    bare_z2minus = at.make_particle_vector(tree["BareZ2_lminus"])
    bare_z2plus = at.make_particle_vector(tree["BareZ2_lplus"])

    first_mask = at.bare_emu_mask(bare_z1minus, bare_z2plus)
    second_mask = at.bare_emu_mask(bare_z2minus, bare_z1plus)
    candidates = [
        {
            "born": born_z1minus + born_z2plus,
            "bare": bare_z1minus + bare_z2plus,
            "mask": first_mask,
        },
        {
            "born": born_z2minus + born_z1plus,
            "bare": bare_z2minus + bare_z1plus,
            "mask": second_mask,
        },
    ]
    return candidates, first_mask | second_mask


def fill_histograms(
    file_names,
    cross_section_weight,
    general,
    scale_histograms,
    pdf4lhc21_histogram,
    nominal_weight_histogram,
    debug=False,
):
    """Fill ZZ scale and comparison histograms from every input chunk.

    Args:
        file_names: Input ROOT paths.
        cross_section_weight: Constant general-spectrum weight.
        general: General and Born/Bare histograms.
        scale_histograms: Raw seven-point scale histograms.
        pdf4lhc21_histogram: Raw PDF4LHC21 central histogram.
        nominal_weight_histogram: Raw NominalWeight histogram.
        debug: Stop after the first chunk when true.

    Returns:
        Total event, selected-event, and selected-candidate counts.
    """

    total_events = 0
    selected_events = 0
    selected_candidates = 0
    pdf_branch = at.LO_PDF_FAMILIES["PDF4LHC21"]["branch"]
    for tree in uproot.iterate(
        [f"{file_name}:Tree" for file_name in file_names],
        step_size=45000,
    ):
        candidates, event_mask = build_dilepton_candidates(tree)
        scale_record = tree[at.LO_SCALE_BRANCH]
        for candidate in candidates:
            mask = candidate["mask"]
            bare_mass = candidate["bare"].m[mask] / GeV
            born_mass = candidate["born"].m[mask] / GeV
            for name in ("rough", "fine", "nominal"):
                general[name].fill(bare_mass, weight=cross_section_weight)
            general["born_selected"].fill(
                born_mass,
                weight=cross_section_weight,
            )
            general["bare_selected"].fill(
                bare_mass,
                weight=cross_section_weight,
            )
            nominal_weights = (
                tree[at.CT09MCS_LO_BRANCH][mask] * cross_section_weight
            )
            nominal_weight_histogram.fill(bare_mass, weight=nominal_weights)
            for point, field in at.LO_SCALE_SOURCES:
                weights = (
                    nominal_weights
                    if field is None
                    else scale_record[field][mask] * cross_section_weight
                )
                scale_histograms[point].fill(bare_mass, weight=weights)
            pdf4lhc21_histogram.fill(
                bare_mass,
                weight=(
                    tree[pdf_branch]["PDFMember0"][mask]
                    * cross_section_weight
                ),
            )
            selected_candidates += int(ak.sum(mask))
        total_events += len(tree)
        selected_events += int(ak.sum(event_mask))
        if debug:
            break
    return total_events, selected_events, selected_candidates


def main():
    """Run the ZZ LO scale analysis from command-line arguments."""

    args = at.Parser(sys.argv[1:]).args
    file_names = [input_file.name for input_file in args.input_files]
    scale_factor = 1.0 if args.cross_section is False else args.cross_section
    at.inspect_lo_scale_schema(file_names, REQUIRED_PARTICLE_BRANCHES)
    general, scale_histograms, pdf4lhc21, nominal_raw = (
        at.initialize_lo_scale_histograms()
    )
    counts = fill_histograms(
        file_names,
        scale_factor,
        general,
        scale_histograms,
        pdf4lhc21,
        nominal_raw,
        debug=args.debug,
    )
    results, coherent_interval = at.calculate_lo_scale_results(
        general["nominal"],
        scale_histograms,
        pdf4lhc21,
        nominal_raw,
    )

    figure_folder = at.create_folder_path(args.output, args.testing)
    for name in ("rough", "fine", "nominal"):
        at.plot_lo_general_histogram(
            general[name],
            os.path.join(
                figure_folder,
                f"DiLeptonMassGeneral{name.capitalize()}.png",
            ),
        )
    at.plot_lo_born_bare_comparison(
        general["born_selected"],
        general["bare_selected"],
        os.path.join(figure_folder, "DiLeptonMass_BornVsBare.png"),
    )
    at.plot_lo_scale_variations(
        results,
        os.path.join(figure_folder, "DiLeptonMassScaleVariations.png"),
        os.path.join(
            figure_folder,
            "DiLeptonMassScaleVariations_Ratio.png",
        ),
    )
    output = at.build_lo_scale_output_histograms(general, results)
    root_path, pickle_path = at.save_lo_outputs(args.output, output)
    total_events, selected_events, selected_candidates = counts
    central, lower, upper = coherent_interval
    _, statistical = at.integrated_value_and_statistical_uncertainty(
        results["statistical"]
    )
    print(f"Input events: {total_events}")
    print(f"Selected events: {selected_events}")
    print(f"Selected candidates: {selected_candidates}")
    print(f"Constant cross-section weight: {scale_factor}")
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
        f"{__file__} INPUT.root -p -o OUTPUT_NAME"
    )


if __name__ == "__main__":
    main()
