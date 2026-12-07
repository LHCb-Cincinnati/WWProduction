"""Analyze Bare-selected ZZ cross-Z pairs and LO PDF uncertainties.

Example:
    conda run -n hep python \
        GenLevelStudies/analysis_pdfreweight_ZZ_MG5_LO.py input_ZZ.root \
        -p -o ZZ_PDF
"""

import os
import sys

import awkward as ak
import numpy as np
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
    accumulators,
    nominal_weight_histogram,
    debug=False,
):
    """Fill ZZ PDF and comparison histograms from every input chunk.

    Args:
        file_names: Input ROOT paths.
        cross_section_weight: Constant general-spectrum weight.
        general: General and Born/Bare histograms.
        accumulators: Compact PDF member accumulators.
        nominal_weight_histogram: Raw CT09MCS reference histogram.
        debug: Stop after the first chunk when true.

    Returns:
        Total event, selected-event, and selected-candidate counts.
    """

    total_events = 0
    selected_events = 0
    selected_candidates = 0
    edges = np.asarray(at.LO_VARIATION_BINS, dtype=float)
    for tree in uproot.iterate(
        [f"{file_name}:Tree" for file_name in file_names],
        step_size=45000,
    ):
        candidates, event_mask = build_dilepton_candidates(tree)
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
            nominal_weight_histogram.fill(
                bare_mass,
                weight=(
                    tree[at.CT09MCS_LO_BRANCH][mask]
                    * cross_section_weight
                ),
            )

            mass_values = ak.to_numpy(bare_mass)
            for family, settings in at.LO_PDF_FAMILIES.items():
                pdf_record = tree[settings["branch"]]
                accumulator = accumulators[family]
                if set(pdf_record.fields) != set(accumulator["members"]):
                    raise ValueError(
                        f"PDF member fields changed within family {family}."
                    )
                for member_index, member in enumerate(accumulator["members"]):
                    member_weights = ak.to_numpy(pdf_record[member][mask])
                    weights = member_weights * cross_section_weight
                    accumulator["sumw"][member_index] += (
                        at.accumulate_weighted_bins(
                            mass_values,
                            weights,
                            edges,
                        )
                    )
                    if member_index == 0:
                        accumulator["central_profile"].fill(
                            mass_values,
                            sample=member_weights,
                        )
                        accumulator["central_sumw2"] += (
                            at.accumulate_weighted_bins(
                                mass_values,
                                np.square(weights),
                                edges,
                            )
                        )
            for family, settings in at.LO_CENTRAL_ONLY_PDFS.items():
                member_weights = ak.to_numpy(tree[settings["branch"]][mask])
                weights = member_weights * cross_section_weight
                accumulator = accumulators[family]
                accumulator["central_profile"].fill(
                    mass_values,
                    sample=member_weights,
                )
                accumulator["sumw"][0] += at.accumulate_weighted_bins(
                    mass_values,
                    weights,
                    edges,
                )
                accumulator["central_sumw2"] += at.accumulate_weighted_bins(
                    mass_values,
                    np.square(weights),
                    edges,
                )
            selected_candidates += int(ak.sum(mask))
        total_events += len(tree)
        selected_events += int(ak.sum(event_mask))
        if debug:
            break
    return total_events, selected_events, selected_candidates


def main():
    """Run the ZZ LO PDF analysis from command-line arguments."""

    args = at.Parser(sys.argv[1:]).args
    file_names = [input_file.name for input_file in args.input_files]
    scale_factor = 1.0 if args.cross_section is False else args.cross_section
    members = at.inspect_lo_pdf_schema(
        file_names,
        REQUIRED_PARTICLE_BRANCHES,
    )
    general, accumulators, nominal_raw = at.initialize_lo_pdf_histograms(
        members
    )
    counts = fill_histograms(
        file_names,
        scale_factor,
        general,
        accumulators,
        nominal_raw,
        debug=args.debug,
    )
    results, ct09_central, pdf4lhc21_interval = at.calculate_lo_pdf_results(
        accumulators,
        general["nominal"],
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
    at.plot_lo_pdf_central_comparison(
        results,
        ct09_central,
        os.path.join(figure_folder, "DiLeptonMassPDFCentralComparison.png"),
    )
    for family in (*at.LO_PDF_FAMILIES, *at.LO_CENTRAL_ONLY_PDFS):
        at.plot_lo_pdf_central_member(
            family,
            results[family]["central_member_raw"],
            os.path.join(
                figure_folder,
                f"DiLeptonMassPDFCentralMemberRawWeight_{family}.png",
            ),
        )
        at.plot_lo_pdf_central_member_profile(
            family,
            results[family]["central_member_profile"],
            os.path.join(
                figure_folder,
                f"DiLeptonMassPDFCentralMemberWeightProfile_{family}.png",
            ),
        )
    for family in at.LO_PDF_FAMILIES:
        at.plot_lo_pdf_family(family, results, figure_folder)
    at.plot_lo_pdf_reweight(
        results["PDF4LHC21"]["ct09_reweight"],
        os.path.join(figure_folder, "PDFReweight_PDF4LHC21OverCT09MCS.png"),
    )

    output = at.build_lo_pdf_output_histograms(
        general,
        results,
        nominal_raw,
        ct09_central,
    )
    root_path, pickle_path = at.save_lo_outputs(args.output, output)
    total_events, selected_events, selected_candidates = counts
    central, lower, upper = pdf4lhc21_interval
    _, statistical = at.integrated_value_and_statistical_uncertainty(
        results["PDF4LHC21"]["statistical"]
    )
    print(f"Input events: {total_events}")
    print(f"Selected events: {selected_events}")
    print(f"Selected candidates: {selected_candidates}")
    print(f"Constant cross-section weight: {scale_factor}")
    for family in at.LO_PDF_FAMILIES:
        value = results[family]["band"][0].sum(flow=True).value
        print(f"{family} central weighted yield: {value}")
    for family in at.LO_CENTRAL_ONLY_PDFS:
        value = results[family]["central"].sum(flow=True).value
        print(f"{family} central weighted yield: {value}")
    print(
        "PDF4LHC21 normalized cross-section central value: "
        f"{central} +/- {statistical} fb (statistical)"
    )
    print(f"PDF4LHC21 68% CL cross-section lower bound: {lower} fb")
    print(f"PDF4LHC21 68% CL cross-section upper bound: {upper} fb")
    print(f"Figures: {figure_folder}")
    print(f"ROOT output: {root_path}")
    print(f"Pickle output: {pickle_path}")
    print(
        "Run with: conda run -n hep python "
        f"{__file__} INPUT.root -p -o OUTPUT_NAME"
    )


if __name__ == "__main__":
    main()
