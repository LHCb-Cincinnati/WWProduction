"""Analyze Bare-selected ttbar masses and modern NLO PDF uncertainties.

Example:
    conda run -n hep python \
        GenLevelStudies/analysis_pdfreweight_ttbar_MG5_NLO.py \
        input_ttbar_NLO.root -c 1.0 -p -o ttbar_NLO_PDF
"""

import os
import sys

import awkward as ak
import numpy as np
import uproot
from hepunits.units import GeV

import AnalysisTools as at


def fill_histograms(
    file_names,
    cross_section_weight,
    general,
    accumulators,
    reference_histogram,
    reference_branch,
    debug=False,
):
    """Fill selected ttbar spectra and compact PDF-member accumulators.

    Args:
        file_names: Input ROOT paths.
        cross_section_weight: Constant per-event normalization.
        general: Common selected dilepton histograms.
        accumulators: Compact PDF member accumulators by family.
        reference_histogram: Raw CT09MCS weighted histogram.
        reference_branch: Resolved CT09MCS branch name.
        debug: Stop after the first input chunk when true.

    Returns:
        Total and selected event counts.
    """

    total_events = 0
    selected_events = 0
    edges = np.asarray(at.VARIATION_BINS, dtype=float)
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
        reference_histogram.fill(
            bare_mass,
            weight=tree[reference_branch][selection] * cross_section_weight,
        )

        mass_values = ak.to_numpy(bare_mass)
        for family, settings in at.NLO_PDF_FAMILIES.items():
            record = tree[settings["branch"]]
            accumulator = accumulators[family]
            if set(record.fields) != set(accumulator["members"]):
                raise ValueError(
                    f"PDF member fields changed within family {family}."
                )
            for member_index, member in enumerate(accumulator["members"]):
                member_weights = ak.to_numpy(record[member][selection])
                weights = member_weights * cross_section_weight
                accumulator["sumw"][member_index] += at.accumulate_weighted_bins(
                    mass_values,
                    weights,
                    edges,
                )
                if member_index == 0:
                    accumulator["central_profile"].fill(
                        mass_values,
                        sample=member_weights,
                    )
                    accumulator["central_sumw2"] += at.accumulate_weighted_bins(
                        mass_values,
                        np.square(weights),
                        edges,
                    )
        total_events += len(tree)
        selected_events += int(ak.sum(selection))
        if debug:
            break
    return total_events, selected_events


def main():
    """Run the ttbar NLO PDF uncertainty workflow."""

    args = at.Parser(sys.argv[1:]).args
    file_names = [input_file.name for input_file in args.input_files]
    cross_section_weight = (
        1.0 if args.cross_section is False else args.cross_section
    )
    pdf_members, reference_branch = at.inspect_nlo_pdf_schema(file_names)
    general, accumulators, reference_raw = at.initialize_nlo_pdf_histograms(
        pdf_members
    )
    total_events, selected_events = fill_histograms(
        file_names,
        cross_section_weight,
        general,
        accumulators,
        reference_raw,
        reference_branch,
        debug=args.debug,
    )
    results, reference_central, pdf4lhc21_interval = (
        at.calculate_nlo_pdf_results(
            accumulators,
            general["nominal"],
            reference_raw,
        )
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
    at.plot_nlo_pdf_central_comparison(
        results,
        reference_central,
        os.path.join(figure_folder, "DiLeptonMassPDFCentralComparison.png"),
    )
    for family, settings in at.NLO_PDF_FAMILIES.items():
        at.plot_nlo_pdf_family(family, results, figure_folder)
        at.plot_pdf_central_member(
            results[family]["central_member_raw"],
            settings["label"],
            settings["color"],
            os.path.join(
                figure_folder,
                f"DiLeptonMassPDFCentralMemberRawWeight_{family}.png",
            ),
            at.VARIATION_BINS,
        )
        at.plot_pdf_central_member_profile(
            results[family]["central_member_profile"],
            settings["label"],
            settings["color"],
            os.path.join(
                figure_folder,
                f"DiLeptonMassPDFCentralMemberWeightProfile_{family}.png",
            ),
            at.VARIATION_BINS,
        )
    at.plot_pdf_reweight(
        results["PDF4LHC21"]["ct09_reweight"],
        os.path.join(
            figure_folder,
            "PDFReweight_PDF4LHC21OverCT09MCS.png",
        ),
    )

    output = at.build_nlo_pdf_output_histograms(
        general,
        results,
        reference_raw,
        reference_central,
    )
    root_path, pickle_path = at.save_histogram_outputs(args.output, output)
    central, lower, upper = pdf4lhc21_interval
    _, statistical = at.integrated_value_and_statistical_uncertainty(
        results["PDF4LHC21"]["statistical"]
    )
    print(f"Input events: {total_events}")
    print(f"Selected events: {selected_events}")
    print(f"Constant cross-section weight: {cross_section_weight}")
    for family in at.NLO_PDF_FAMILIES:
        value = results[family]["band"][0].sum(flow=True).value
        print(f"{family} central weighted yield: {value}")
    print(
        "PDF4LHC21 normalized cross section: "
        f"{central} +/- {statistical} fb (statistical)"
    )
    print(f"PDF4LHC21 68% CL lower bound: {lower} fb")
    print(f"PDF4LHC21 68% CL upper bound: {upper} fb")
    print(f"Figures: {figure_folder}")
    print(f"ROOT output: {root_path}")
    print(f"Pickle output: {pickle_path}")
    print(
        "Run with: conda run -n hep python "
        "GenLevelStudies/analysis_pdfreweight_ttbar_MG5_NLO.py INPUT.root "
        "-c WEIGHT -p -o OUTPUT_NAME"
    )


if __name__ == "__main__":
    main()
