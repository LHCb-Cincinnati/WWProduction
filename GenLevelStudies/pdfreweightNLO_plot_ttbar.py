"""Plot ttbar PDF k-factors from NLO and LO histogram files.

The first input is the NLO PDF histogram pickle and the second input is the
constant-weight LO histogram pickle. Every PDF central, lower, and upper
prediction is divided independently by the same LO spectrum.

Example:
    conda run -n hep python GenLevelStudies/pdfreweightNLO_plot_ttbar.py \
        GenLevelStudies/Histograms/ttbar_NLO_PDF.pkl \
        GenLevelStudies/Histograms/ttbar_LO.pkl -p -o ttbar_PDF_KFactor
"""

import os
import sys

import matplotlib.pyplot as plt
import numpy as np

import AnalysisTools as at


def build_pdf_kfactors(nlo_histograms, lo_histograms):
    """Divide every NLO PDF central and error limit by the LO spectrum.

    Args:
        nlo_histograms: NLO PDF histogram mapping.
        lo_histograms: Constant-weight LO histogram mapping.

    Returns:
        Derived PDF k-factor histogram mapping.
    """

    denominator = at.require_histogram(
        lo_histograms,
        "DileptonKFactorFine",
        "LO histogram file",
    )
    output = {}
    for family in at.NLO_PDF_FAMILIES:
        central_numerator = at.require_histogram(
            nlo_histograms,
            f"DiLeptonMass_{family}_Statistical",
            "NLO PDF histogram file",
        )
        lower_numerator = at.require_histogram(
            nlo_histograms,
            f"DiLeptonMass_{family}_Lower68CL",
            "NLO PDF histogram file",
        )
        upper_numerator = at.require_histogram(
            nlo_histograms,
            f"DiLeptonMass_{family}_Upper68CL",
            "NLO PDF histogram file",
        )
        output[f"KFactor_{family}_Central"] = at.divide_bh_histograms(
            central_numerator,
            denominator,
        )
        output[f"KFactor_{family}_Lower68CL"] = at.divide_bh_histograms(
            lower_numerator,
            denominator,
        )
        output[f"KFactor_{family}_Upper68CL"] = at.divide_bh_histograms(
            upper_numerator,
            denominator,
        )
    return output


def relative_pdf_envelope(central, lower, upper):
    """Calculate lower and upper PDF limits relative to central k-factor.

    Args:
        central: Central k-factor histogram.
        lower: Lower PDF k-factor histogram.
        upper: Upper PDF k-factor histogram.

    Returns:
        Central, lower, and upper relative arrays with undefined bins masked.
    """

    central_values = np.asarray(central.view().value, dtype=float)
    central_ratio = np.where(np.isfinite(central_values), 1.0, np.nan)
    lower_ratio = np.full_like(central_values, np.nan, dtype=float)
    upper_ratio = np.full_like(central_values, np.nan, dtype=float)
    valid = np.isfinite(central_values) & (central_values != 0)
    np.divide(lower.view().value, central_values, out=lower_ratio, where=valid)
    np.divide(upper.view().value, central_values, out=upper_ratio, where=valid)
    return central_ratio, lower_ratio, upper_ratio


def plot_pdf_kfactors(kfactors, output_folder):
    """Plot PDF k-factors with a common PDF4LHC21 reference envelope.

    Args:
        kfactors: Derived PDF k-factor histogram mapping.
        output_folder: Destination figure directory.
    """

    primary_settings = at.NLO_PDF_FAMILIES["PDF4LHC21"]
    primary_central = kfactors["KFactor_PDF4LHC21_Central"]
    primary_lower = kfactors["KFactor_PDF4LHC21_Lower68CL"]
    primary_upper = kfactors["KFactor_PDF4LHC21_Upper68CL"]
    primary_edges = primary_central.axes[0].edges
    primary_relative = relative_pdf_envelope(
        primary_central,
        primary_lower,
        primary_upper,
    )

    fig, axis = plt.subplots()
    axis.fill_between(
        primary_edges,
        at.step_values(primary_lower.view().value),
        at.step_values(primary_upper.view().value),
        step="post",
        color=primary_settings["color"],
        alpha=0.18,
        label="PDF4LHC21 68% CL uncertainty",
    )
    for family, settings in at.NLO_PDF_FAMILIES.items():
        central = kfactors[f"KFactor_{family}_Central"]
        axis.stairs(
            central.view().value,
            central.axes[0].edges,
            color=settings["color"],
            label=settings["label"],
        )
    axis.set_xlim(0, at.DILEPTON_MASS_PLOT_MAX)
    axis.set_xlabel(r"$m(e\mu)$ [GeV]")
    axis.set_ylabel("K-factor (NLO/LO)")
    axis.legend(fontsize=13)
    fig.tight_layout()
    fig.savefig(os.path.join(output_folder, "KFactorwPDFFamilies.png"))
    plt.close(fig)

    for family, settings in at.NLO_PDF_FAMILIES.items():
        central = kfactors[f"KFactor_{family}_Central"]
        lower = kfactors[f"KFactor_{family}_Lower68CL"]
        upper = kfactors[f"KFactor_{family}_Upper68CL"]
        central_ratio, lower_ratio, upper_ratio = relative_pdf_envelope(
            central,
            lower,
            upper,
        )
        edges = central.axes[0].edges
        fig, (spectrum_axis, ratio_axis) = plt.subplots(
            2,
            1,
            sharex=True,
            constrained_layout=True,
            gridspec_kw={"height_ratios": [3, 1]},
        )
        if family != "PDF4LHC21":
            spectrum_axis.fill_between(
                primary_edges,
                at.step_values(primary_lower.view().value),
                at.step_values(primary_upper.view().value),
                step="post",
                facecolor="none",
                edgecolor=primary_settings["color"],
                hatch="///",
                linewidth=0.8,
                alpha=0.45,
                label="PDF4LHC21 68% CL uncertainty",
            )
        spectrum_axis.stairs(
            central.view().value,
            edges,
            color=settings["color"],
            linewidth=2,
            label=f"{settings['label']} central k-factor",
        )
        spectrum_axis.fill_between(
            edges,
            at.step_values(lower.view().value),
            at.step_values(upper.view().value),
            step="post",
            color=settings["color"],
            alpha=0.25,
            label=settings["method_label"],
        )
        spectrum_axis.errorbar(
            at.statistical_marker_centers(
                central,
                nominal_bins=at.VARIATION_BINS,
            ),
            central.view().value,
            yerr=np.sqrt(central.view().variance),
            color="black",
            linestyle="",
            marker=".",
            label="Propagated statistical uncertainty",
        )
        ratio_axis.axhline(1.0, color="black", linewidth=1)
        ratio_axis.stairs(
            central_ratio,
            edges,
            color=settings["color"],
        )
        ratio_axis.fill_between(
            edges,
            at.step_values(lower_ratio),
            at.step_values(upper_ratio),
            step="post",
            color=settings["color"],
            alpha=0.25,
        )
        if family != "PDF4LHC21":
            ratio_axis.fill_between(
                primary_edges,
                at.step_values(primary_relative[1]),
                at.step_values(primary_relative[2]),
                step="post",
                facecolor="none",
                edgecolor=primary_settings["color"],
                hatch="///",
                linewidth=0.8,
                alpha=0.45,
            )
        spectrum_axis.set_xlim(0, at.DILEPTON_MASS_PLOT_MAX)
        spectrum_axis.set_ylabel("K-factor")
        spectrum_axis.legend(fontsize=12)
        ratio_axis.set_ylim(
            *at.centered_ratio_limits(
                lower_ratio,
                central_ratio,
                upper_ratio,
                primary_relative[1],
                primary_relative[2],
            )
        )
        ratio_axis.set_xlabel(r"$m(e\mu)$ [GeV]")
        ratio_axis.set_ylabel("PDF / central")
        fig.savefig(
            os.path.join(
                output_folder,
                f"KFactorwPDFVariations_{family}.png",
            )
        )
        plt.close(fig)


def main():
    """Load NLO/LO histograms, calculate PDF k-factors, and plot them."""

    args = at.Parser(sys.argv[1:], min_num_files=2).args
    nlo_path = args.input_files[0].name
    lo_path = args.input_files[1].name
    nlo_histograms = at.load_histogram_pickle(nlo_path)
    lo_histograms = at.load_histogram_pickle(lo_path)
    kfactors = build_pdf_kfactors(nlo_histograms, lo_histograms)
    figure_folder = at.create_folder_path(args.output, args.testing)
    plot_pdf_kfactors(kfactors, figure_folder)
    root_path, pickle_path = at.save_histogram_outputs(args.output, kfactors)
    print(f"NLO input: {nlo_path}")
    print(f"LO input: {lo_path}")
    print(f"Figures: {figure_folder}")
    print(f"ROOT output: {root_path}")
    print(f"Pickle output: {pickle_path}")
    print(
        "Run with: conda run -n hep python "
        "GenLevelStudies/pdfreweightNLO_plot_ttbar.py NLO.pkl LO.pkl "
        "-p -o OUTPUT_NAME"
    )


if __name__ == "__main__":
    main()
