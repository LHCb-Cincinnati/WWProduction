"""Plot ttbar scale-variation k-factors from NLO and LO histogram files.

The first input is the NLO scale histogram pickle and the second input is the
constant-weight LO histogram pickle. Additional parser inputs are ignored.

Example:
    conda run -n hep python GenLevelStudies/kfactor_plot_ttbar.py \
        GenLevelStudies/Histograms/ttbar_NLO_Scale.pkl \
        GenLevelStudies/Histograms/ttbar_LO.pkl -p -o ttbar_Scale_KFactor
"""

import os
import sys
import warnings

import matplotlib.pyplot as plt
import numpy as np
from iminuit import Minuit

import AnalysisTools as at


FIT_SEEDS = {
    "central": (1.35, 0.60, -0.008),
    "lower": (1.25, 0.55, -0.009),
    "upper": (1.40, 0.88, -0.013),
}

FIT_LIMITS = {
    "central": ((0.5, 3.0), (0.4, 0.9), (-0.03, -0.001)),
    "lower": ((0.4, 3.0), (0.3, 0.8), (-0.03, -0.001)),
    "upper": ((0.5, 3.0), (0.7, 1.05), (-0.04, -0.002)),
}
SCALE_RATIO_LIMITS = (0.6, 1.4)


def exp_decay(x, a, b, c):
    """Evaluate the established ttbar exponential k-factor model.

    Args:
        x: Dilepton masses in GeV.
        a: Exponential amplitude.
        b: Asymptotic offset.
        c: Exponential slope.

    Returns:
        Model values at ``x``.
    """

    return a * np.exp(c * x) + b


def build_scale_kfactors(nlo_histograms, lo_histograms):
    """Divide NLO scale predictions by the constant-weight LO spectrum.

    Args:
        nlo_histograms: NLO histogram mapping.
        lo_histograms: LO histogram mapping.

    Returns:
        Derived scale k-factor histogram mapping.
    """

    denominator = at.require_histogram(
        lo_histograms,
        "DileptonKFactorFine",
        "LO histogram file",
    )
    central_numerator = at.require_histogram(
        nlo_histograms,
        "DiLeptonMassScaleStatistical",
        "NLO scale histogram file",
    )
    lower_numerator = at.require_histogram(
        nlo_histograms,
        "DiLeptonMassScaleLowerEnvelope",
        "NLO scale histogram file",
    )
    upper_numerator = at.require_histogram(
        nlo_histograms,
        "DiLeptonMassScaleUpperEnvelope",
        "NLO scale histogram file",
    )
    profile_key = (
        "DileptonKFactorProfile"
        if "DileptonKFactorProfile" in lo_histograms
        else "DiLeptonMassProfile"
    )
    profile = at.require_histogram(
        lo_histograms,
        profile_key,
        "LO histogram file",
    )
    central = at.divide_bh_histograms(central_numerator, denominator)
    lower = at.divide_bh_histograms(lower_numerator, denominator)
    upper = at.divide_bh_histograms(upper_numerator, denominator)
    return {
        "KFactorScaleCentral": central,
        "KFactorScaleLowerEnvelope": lower,
        "KFactorScaleUpperEnvelope": upper,
        "KFactorScaleMassProfile": profile,
        "DileptonKFactorFine_mu10": central,
        "DileptonKFactorFine_lowerenv": lower,
        "DileptonKFactorFine_upperenv": upper,
        "DiLeptonMassProfile": profile,
    }


def fit_exponential(histogram, profile, fit_name):
    """Fit one k-factor curve, retaining an explicitly invalid fallback.

    Args:
        histogram: K-factor histogram to fit.
        profile: LO mean-mass profile used as bin coordinates.
        fit_name: ``central``, ``lower``, or ``upper``.

    Returns:
        Parameter array, validity flag, and fit-quality text.
    """

    values = np.asarray(histogram.view().value, dtype=float)
    variances = np.asarray(histogram.view().variance, dtype=float)
    coordinates = np.asarray(profile.view().value, dtype=float)
    errors = np.sqrt(variances)
    valid_bins = (
        np.isfinite(values)
        & np.isfinite(errors)
        & np.isfinite(coordinates)
        & (errors > 0)
        & (coordinates > 0)
        & (coordinates <= at.DILEPTON_MASS_PLOT_MAX)
    )
    seed = np.asarray(FIT_SEEDS[fit_name], dtype=float)
    if np.count_nonzero(valid_bins) < 3:
        warnings.warn(
            f"{fit_name} exponential fit is underconstrained; drawing the "
            "seed curve as an invalid fit.",
            RuntimeWarning,
        )
        return seed, False, "underconstrained"
    try:
        fit_x = coordinates[valid_bins]
        fit_y = values[valid_bins]
        fit_error = errors[valid_bins]

        def least_squares(a, b, c):
            """Return chi-squared for the selected finite fit bins."""

            residual = (fit_y - exp_decay(fit_x, a, b, c)) / fit_error
            return float(np.sum(np.square(residual)))

        minimizer = Minuit(
            least_squares,
            a=seed[0],
            b=seed[1],
            c=seed[2],
        )
        minimizer.limits = FIT_LIMITS[fit_name]
        minimizer.migrad()
        minimizer.hesse()
        parameters = np.asarray(
            [minimizer.values[name] for name in ("a", "b", "c")],
            dtype=float,
        )
        fit_valid = bool(minimizer.valid and np.all(np.isfinite(parameters)))
        number_degrees_of_freedom = int(np.count_nonzero(valid_bins) - 3)
        quality = (
            f"chi2/ndof={minimizer.fval:.2f}/{number_degrees_of_freedom}"
            if np.isfinite(minimizer.fval)
            else "non-finite objective"
        )
        if not fit_valid:
            warnings.warn(
                f"{fit_name} exponential fit is invalid ({quality}); drawing "
                "the returned curve with an invalid-fit label.",
                RuntimeWarning,
            )
        return parameters, fit_valid, quality
    except Exception as error:
        warnings.warn(
            f"{fit_name} exponential fit failed ({error}); drawing the seed "
            "curve as an invalid fit.",
            RuntimeWarning,
        )
        return seed, False, str(error)


def _relative_envelope(central, lower, upper):
    """Calculate lower and upper scale envelopes relative to central.

    Args:
        central: Central k-factor histogram.
        lower: Lower k-factor envelope.
        upper: Upper k-factor envelope.

    Returns:
        Lower and upper relative arrays.
    """

    central_values = central.view().value
    lower_ratio = np.full_like(central_values, np.nan, dtype=float)
    upper_ratio = np.full_like(central_values, np.nan, dtype=float)
    valid = np.isfinite(central_values) & (central_values != 0)
    np.divide(lower.view().value, central_values, out=lower_ratio, where=valid)
    np.divide(upper.view().value, central_values, out=upper_ratio, where=valid)
    return lower_ratio, upper_ratio


def plot_scale_kfactors(kfactors, output_folder):
    """Create fitted, histogram-overlay, and statistical k-factor figures.

    Args:
        kfactors: Derived scale k-factor histogram mapping.
        output_folder: Destination figure directory.
    """

    central = kfactors["KFactorScaleCentral"]
    lower = kfactors["KFactorScaleLowerEnvelope"]
    upper = kfactors["KFactorScaleUpperEnvelope"]
    profile = kfactors["KFactorScaleMassProfile"]
    fits = {
        name: fit_exponential(histogram, profile, name)
        for name, histogram in (
            ("central", central),
            ("lower", lower),
            ("upper", upper),
        )
    }
    x_fine = np.linspace(
        central.axes[0].edges[0],
        at.DILEPTON_MASS_PLOT_MAX,
        500,
    )
    fit_values = {
        name: exp_decay(x_fine, *fit[0]) for name, fit in fits.items()
    }
    lower_ratio, upper_ratio = _relative_envelope(central, lower, upper)

    for include_histograms, file_name in (
        (False, "KFactorwScaleVariations.png"),
        (True, "KFactorwScaleVariationsAndHistograms.png"),
    ):
        fig, (spectrum_axis, ratio_axis) = plt.subplots(
            2,
            1,
            sharex=True,
            constrained_layout=True,
            gridspec_kw={"height_ratios": [4, 1]},
        )
        spectrum_axis.stairs(
            central.view().value,
            central.axes[0].edges,
            color="black",
            label="Central k-factor",
        )
        spectrum_axis.errorbar(
            profile.view().value,
            central.view().value,
            yerr=np.sqrt(central.view().variance),
            color="black",
            linestyle="",
            marker=".",
            label="Statistical uncertainty",
        )
        central_style = "-" if fits["central"][1] else "--"
        central_label = (
            "Central exponential fit"
            if fits["central"][1]
            else "Central invalid fit"
        )
        spectrum_axis.plot(
            x_fine,
            fit_values["central"],
            color="black",
            linestyle=central_style,
            label=central_label,
        )
        spectrum_axis.fill_between(
            x_fine,
            np.minimum(fit_values["lower"], fit_values["upper"]),
            np.maximum(fit_values["lower"], fit_values["upper"]),
            color="blue",
            alpha=0.25,
            label=(
                "Scale-envelope fits"
                if fits["lower"][1] and fits["upper"][1]
                else "Scale-envelope invalid fits"
            ),
        )
        if include_histograms:
            spectrum_axis.stairs(
                lower.view().value,
                lower.axes[0].edges,
                color="blue",
                linestyle=":",
                label="Scale-envelope histograms",
            )
            spectrum_axis.stairs(
                upper.view().value,
                upper.axes[0].edges,
                color="blue",
                linestyle=":",
            )
        ratio_axis.axhline(1.0, color="black", linewidth=1)
        ratio_axis.fill_between(
            central.axes[0].edges,
            at.step_values(lower_ratio),
            at.step_values(upper_ratio),
            step="post",
            color="blue",
            alpha=0.25,
        )
        spectrum_axis.set_xlim(0, at.DILEPTON_MASS_PLOT_MAX)
        spectrum_axis.set_ylabel("K-factor")
        spectrum_axis.legend(fontsize=13)
        ratio_axis.set_ylim(*SCALE_RATIO_LIMITS)
        ratio_axis.set_xlabel(r"$m(e\mu)$ [GeV]")
        ratio_axis.set_ylabel("Scale / central")
        fig.savefig(os.path.join(output_folder, file_name))
        plt.close(fig)

    fig, axis = plt.subplots()
    axis.stairs(
        central.view().value,
        central.axes[0].edges,
        color="black",
        label="NLO / LO",
    )
    axis.errorbar(
        profile.view().value,
        central.view().value,
        yerr=np.sqrt(central.view().variance),
        color="black",
        linestyle="",
        marker=".",
        label="Propagated statistical uncertainty",
    )
    axis.set_xlim(0, at.DILEPTON_MASS_PLOT_MAX)
    axis.set_xlabel(r"$m(e\mu)$ [GeV]")
    axis.set_ylabel("Reweight factor (NLO/LO)")
    axis.legend(fontsize=14)
    fig.tight_layout()
    fig.savefig(os.path.join(output_folder, "KFactorwErrors.png"))
    plt.close(fig)

    for name, (_, valid, quality) in fits.items():
        state = "valid" if valid else "invalid"
        print(f"{name.capitalize()} fit: {state}; {quality}")


def main():
    """Load NLO/LO histograms, calculate scale k-factors, and plot them."""

    args = at.Parser(sys.argv[1:], min_num_files=2).args
    nlo_path = args.input_files[0].name
    lo_path = args.input_files[1].name
    nlo_histograms = at.load_histogram_pickle(nlo_path)
    lo_histograms = at.load_histogram_pickle(lo_path)
    kfactors = build_scale_kfactors(nlo_histograms, lo_histograms)
    figure_folder = at.create_folder_path(args.output, args.testing)
    plot_scale_kfactors(kfactors, figure_folder)
    root_path, pickle_path = at.save_histogram_outputs(args.output, kfactors)
    print(f"NLO input: {nlo_path}")
    print(f"LO input: {lo_path}")
    print(f"Figures: {figure_folder}")
    print(f"ROOT output: {root_path}")
    print(f"Pickle output: {pickle_path}")
    print(
        "Run with: conda run -n hep python "
        "GenLevelStudies/kfactor_plot_ttbar.py NLO.pkl LO.pkl "
        "-p -o OUTPUT_NAME"
    )


if __name__ == "__main__":
    main()
