"""Shared histogram, uncertainty, selection, and plotting analysis tools.

Example:
    import AnalysisTools as at

    ratio = at.divide_bh_histograms(nlo_histogram, lo_histogram)
"""

# Imports
# Standard Library Packages
import argparse
import pdb
import os
import pickle
import re
import warnings
import logging
# 3rd Party Packages
import numpy as np
import matplotlib
import matplotlib.pyplot as plt
import boost_histogram as bh
# HEP Packages
import awkward as ak
import mplhep as hep
import vector
import uproot
from hepunits.units import GeV

# General Plotting Settings
matplotlib.use('AGG') # Change matplotlib backend
# Load style sheet
plt.style.use(hep.style.LHCb2)  # or ATLAS/LHCb2

CT09MCS_NLO_BRANCH_ALIASES = ("PDF_variation", "PDFVariation")
CT09MCS_LO_BRANCH = "NominalWeight"
DILEPTON_MASS_PLOT_MAX = 300.0

VARIATION_BINS = list(np.linspace(0, 100, 4)) + [150, 200, 2000]
NLO_PDF_FAMILIES = {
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
NLO_SCALE_BRANCH = "scale_variation_1"
NLO_SCALE_POINTS = (
    (1.0, 1.0),
    (0.5, 0.5),
    (0.5, 1.0),
    (1.0, 0.5),
    (1.0, 2.0),
    (2.0, 1.0),
    (2.0, 2.0),
)
NLO_PDF4LHC21_BRANCH = NLO_PDF_FAMILIES["PDF4LHC21"]["branch"]
NLO_PDF4LHC21_CENTRAL_MEMBER = "PDFMember0"
STANDARD_DILEPTON_BRANCH_MAP = {
    "born_lepton": "BornLepton",
    "born_antilepton": "BornAntiLepton",
    "bare_lepton": "BareLepton",
    "bare_antilepton": "BareAntiLepton",
}
TTBAR_LO_TARGET_DILEPTON_BRANCH_MAP = {
    "born_lepton": "BornTargetLepton",
    "born_antilepton": "BornTargetAntiLepton",
    "bare_lepton": "BareTargetLepton",
    "bare_antilepton": "BareTargetAntiLepton",
}
TTBAR_LO_DILEPTON_BRANCH_SCHEMAS = (
    TTBAR_LO_TARGET_DILEPTON_BRANCH_MAP,
    STANDARD_DILEPTON_BRANCH_MAP,
)
REQUIRED_DILEPTON_BRANCHES = set(STANDARD_DILEPTON_BRANCH_MAP.values())

LO_VARIATION_BINS = VARIATION_BINS
LO_PDF_FAMILIES = {
    "PDF4LHC21": {
        "branch": "PDF4LHC21_mc",
        "members": 101,
        "label": "PDF4LHC21 NNLO MC",
        "method": "ordered",
        "method_label": "68% CL ordered replica interval",
        "color": "purple",
    },
    "PDF4LHC15": {
        "branch": "PDF4LHC15_nlo_mc",
        "members": 101,
        "label": "PDF4LHC15 NLO MC",
        "method": "ordered",
        "method_label": "68% CL ordered replica interval",
        "color": "#A65300",
    },
    "NNPDF31LO": {
        "branch": "NNPDF31_lo_as_0118",
        "members": 101,
        "label": "NNPDF3.1 LO",
        "method": "replica_stddev",
        "method_label": "68% CL replica standard deviation",
        "color": "green",
    },
    "MSHT20LO": {
        "branch": "MSHT20lo_as130",
        "members": 61,
        "label": "MSHT20 LO",
        "method": "asymmetric_hessian",
        "method_label": "68% CL asymmetric Hessian",
        "confidence_scale": 1.0,
        "color": "darkred",
    },
}
LO_CENTRAL_ONLY_PDFS = {
    "CT18LO": {
        "branch": "CT18LO",
        "label": "CT18 LO",
        "color": "blue",
    },
}
LO_SCALE_BRANCH = "Central_scale_variation"
LO_SCALE_SOURCES = (
    ((1.0, 1.0), None),
    ((0.5, 0.5), "MUR_0_5_MUF_0_5"),
    ((0.5, 1.0), "MUR_0_5"),
    ((1.0, 0.5), "MUF_0_5"),
    ((1.0, 2.0), "MUF_2_0"),
    ((2.0, 1.0), "MUR_2_0"),
    ((2.0, 2.0), "MUR_2_0_MUF_2_0"),
)


def make_weight_histogram(axis):
    """Create an empty one-dimensional weighted histogram.

    Args:
        axis: Boost-histogram axis.

    Returns:
        Histogram using weighted storage.
    """

    return bh.Histogram(axis, storage=bh.storage.Weight())


def make_mean_profile(axis):
    """Create a one-dimensional Boost profile storing an arithmetic mean.

    Args:
        axis: Boost-histogram axis.

    Returns:
        Histogram using native ``Mean`` profile storage.
    """

    return bh.Histogram(axis, storage=bh.storage.Mean())


def profile_standard_deviation(profile, flow=False):
    """Return the population standard deviation stored by a Mean profile.

    Empty and single-entry bins have zero spread. This is deliberately the
    distribution width, not the standard error on the bin mean.

    Args:
        profile: Boost histogram using ``bh.storage.Mean``.
        flow: Include underflow and overflow bins when true.

    Returns:
        One standard deviation per requested profile bin.

    Raises:
        TypeError: If the histogram does not use Mean profile storage.
    """

    if profile.storage_type is not bh.storage.Mean:
        raise TypeError("Profile must use boost_histogram Mean storage.")
    view = profile.view(flow=flow)
    variance = np.zeros_like(view.value, dtype=float)
    np.divide(
        view._sum_of_deltas_squared,
        view.count,
        out=variance,
        where=view.count > 1,
    )
    return np.sqrt(np.maximum(variance, 0.0))


def initialize_pdf_member_accumulators(pdf_members, bin_edges):
    """Create compact member arrays and one central-weight profile per PDF.

    Args:
        pdf_members: Ordered PDF member names keyed by family.
        bin_edges: Dilepton-mass bin edges shared by the accumulators.

    Returns:
        Dictionary containing member sums, central sum-of-squares, and a
        native Boost Mean profile for each PDF family.
    """

    edges = np.asarray(bin_edges, dtype=float)
    if edges.ndim != 1 or len(edges) < 2 or np.any(np.diff(edges) <= 0):
        raise ValueError("PDF accumulator bin edges must be increasing.")
    number_bins_with_flow = len(edges) + 1
    return {
        family: {
            "members": list(members),
            "sumw": np.zeros((len(members), number_bins_with_flow)),
            "central_sumw2": np.zeros(number_bins_with_flow),
            "central_profile": make_mean_profile(bh.axis.Variable(edges)),
        }
        for family, members in pdf_members.items()
    }


def profile_to_weight_histogram(profile):
    """Convert an internal Mean accumulator to a public profile histogram.

    The returned histogram stores the profile mean as its bin value and the
    population standard deviation squared as its variance. Using Boost Weight
    storage makes the same object portable through older Uproot releases while
    preserving the requested visible values and errors in ROOT and pickle.

    Args:
        profile: Boost histogram using ``bh.storage.Mean``.

    Returns:
        Weighted Boost histogram with matching one-dimensional bins and flow.

    Raises:
        TypeError: If ``profile`` does not use Mean storage.
        ValueError: If the profile is not one-dimensional.
    """

    if profile.storage_type is not bh.storage.Mean:
        raise TypeError("Profile must use boost_histogram Mean storage.")
    if len(profile.axes) != 1:
        raise ValueError("Only one-dimensional PDF profiles are supported.")
    output = make_weight_histogram(
        bh.axis.Variable(profile.axes[0].edges)
    )
    output.view(flow=True).value[...] = profile.values(flow=True)
    output.view(flow=True).variance[...] = np.square(
        profile_standard_deviation(profile, flow=True)
    )
    return output


def pdf_member_number(field_name):
    """Extract the integer from a ``PDFMemberN`` field name.

    Args:
        field_name: ROOT record-field name.

    Returns:
        Numeric PDF member index.

    Raises:
        ValueError: The field does not use the required naming convention.
    """

    prefix = "PDFMember"
    if not field_name.startswith(prefix):
        raise ValueError(f"Unrecognized PDF member field: {field_name}")
    member_text = field_name[len(prefix):]
    if not member_text.isdigit():
        raise ValueError(f"Unrecognized PDF member field: {field_name}")
    return int(member_text)


def accumulate_weighted_bins(values, weights, edges):
    """Accumulate weighted values into regular and flow bins.

    Args:
        values: Values to bin.
        weights: Per-value weights.
        edges: Regular-bin edges.

    Returns:
        Weighted sums ordered as underflow, regular bins, and overflow.

    Raises:
        ValueError: Values and weights have different shapes.
    """

    values_array = np.asarray(values, dtype=float)
    weights_array = np.asarray(weights, dtype=float)
    if values_array.shape != weights_array.shape:
        raise ValueError("Values and weights must have matching shapes.")
    bin_indices = np.searchsorted(edges, values_array, side="right")
    return np.bincount(
        bin_indices,
        weights=weights_array,
        minlength=len(edges) + 1,
    ).astype(float)


def histogram_from_flow_values(axis, values, variances=None):
    """Create a weighted histogram from arrays containing flow bins.

    Args:
        axis: Histogram axis.
        values: Bin values including underflow and overflow.
        variances: Optional bin variances including flow bins.

    Returns:
        Populated weighted histogram.

    Raises:
        ValueError: An input array does not match the histogram shape.
    """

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


def step_values(values):
    """Extend bin values for a Matplotlib post-step band.

    Args:
        values: One value per regular bin.

    Returns:
        Values with the last bin repeated.
    """

    values = np.asarray(values, dtype=float)
    return np.append(values, values[-1])


def centered_ratio_limits(
    *value_arrays,
    center=1.0,
    padding_fraction=0.1,
    minimum_half_range=0.05,
    height_scale=1.5,
):
    """Return y-axis limits symmetric around a ratio reference value.

    Non-finite entries are ignored, allowing callers to mask empty histogram
    bins with NaN. The limits include the largest supplied deviation plus a
    fractional margin, while retaining a useful range for values equal to the
    reference.

    Args:
        *value_arrays: Arrays containing visible ratio values or error limits.
        center: Ratio value placed at the exact y-axis midpoint.
        padding_fraction: Fractional margin applied to the largest deviation.
        minimum_half_range: Smallest distance on either side of the center.
        height_scale: Multiplicative expansion of the final half-range. The
            default gives the ratio plots 50% more vertical space.

    Returns:
        Lower and upper y-axis limits.

    Raises:
        ValueError: A padding or range-setting argument is invalid.
    """

    if padding_fraction < 0:
        raise ValueError("Ratio-axis padding must be non-negative.")
    if minimum_half_range <= 0:
        raise ValueError("Ratio-axis minimum half-range must be positive.")
    if height_scale <= 0:
        raise ValueError("Ratio-axis height scale must be positive.")
    finite_arrays = []
    for values in value_arrays:
        array = np.asarray(values, dtype=float).ravel()
        finite_arrays.append(array[np.isfinite(array)])
    finite_arrays = [array for array in finite_arrays if array.size]
    if finite_arrays:
        maximum_deviation = np.max(
            np.abs(np.concatenate(finite_arrays) - center)
        )
    else:
        maximum_deviation = 0.0
    half_range = height_scale * max(
        minimum_half_range,
        maximum_deviation * (1.0 + padding_fraction),
    )
    return center - half_range, center + half_range


def statistical_marker_centers(histogram, nominal_bins=None, last_x=250.0):
    """Return plotting centers with an optional wide-bin display override.

    Args:
        histogram: Histogram providing the bin centers.
        nominal_bins: Optional edges identifying the special wide-bin axis.
        last_x: Display coordinate for the final nominal bin.

    Returns:
        Floating-point bin centers.
    """

    centers = np.asarray(histogram.axes[0].centers, dtype=float).copy()
    if nominal_bins is not None and np.array_equal(
        histogram.axes[0].edges,
        np.asarray(nominal_bins),
    ):
        centers[-1] = last_x
    return centers


def integrated_value_and_statistical_uncertainty(histogram):
    """Integrate values and independent statistical variances, including flow.

    Args:
        histogram: Weighted histogram to integrate.

    Returns:
        Integrated value and square root of the summed variance.
    """

    view = histogram.view(flow=True)
    return float(np.sum(view.value)), float(np.sqrt(np.sum(view.variance)))


def make_particle_vector(particle_record):
    """Create momentum vectors from an Awkward particle record.

    Args:
        particle_record (ak.Array): Record with ``px``, ``py``, ``pz``, ``e``,
            and ``pid`` fields. Momenta are interpreted as GeV.

    Returns:
        ak.Array: Vector objects with an attached PDG-ID field.
    """

    return vector.zip(
        {
            "px": particle_record.px * GeV,
            "py": particle_record.py * GeV,
            "pz": particle_record.pz * GeV,
            "e": particle_record.e * GeV,
            "pid": particle_record.pid,
        }
    )


def bare_emu_mask(first_lepton, second_lepton):
    """Select a forward, separated, opposite-sign Bare e-mu pair.

    Both leptons must satisfy ``2.2 < eta < 4.4``. The electron must have
    ``pT > 30 GeV``, the muon must have ``pT > 25 GeV``, and the pair must
    have ``deltaR > 0.1``. The arguments may be supplied in either flavor or
    charge order.

    Args:
        first_lepton: First Bare lepton vector array.
        second_lepton: Second Bare lepton vector array.

    Returns:
        Boolean mask selecting the accepted e-mu pairs.
    """

    electron = ak.where(
        abs(first_lepton.pid) == 11,
        first_lepton,
        second_lepton,
    )
    muon = ak.where(
        abs(first_lepton.pid) == 13,
        first_lepton,
        second_lepton,
    )
    emu = (
        ((abs(first_lepton.pid) == 11) & (abs(second_lepton.pid) == 13))
        | ((abs(first_lepton.pid) == 13) & (abs(second_lepton.pid) == 11))
    )
    return (
        (first_lepton.eta > 2.2)
        & (first_lepton.eta < 4.4)
        & (second_lepton.eta > 2.2)
        & (second_lepton.eta < 4.4)
        & emu
        & (first_lepton.pid * second_lepton.pid < 0)
        & (electron.pt / GeV > 30)
        & (muon.pt / GeV > 25)
        & (abs(first_lepton.deltaR(second_lepton)) > 0.1)
    )


def resolve_dilepton_branch_map(
    branch_names,
    accepted_schemas=(STANDARD_DILEPTON_BRANCH_MAP,),
):
    """Resolve one complete Born/Bare particle-branch naming convention.

    Args:
        branch_names: Available top-level ROOT or Awkward field names.
        accepted_schemas: Ordered branch mappings to accept. The first
            complete mapping is preferred when a file contains several.

    Returns:
        Copy of the first complete logical-to-physical branch mapping.

    Raises:
        KeyError: None of the accepted schemas is complete.
    """

    available = set(branch_names)
    for schema in accepted_schemas:
        if set(schema.values()).issubset(available):
            return dict(schema)
    alternatives = [sorted(schema.values()) for schema in accepted_schemas]
    raise KeyError(
        "No complete Born/Bare dilepton branch schema found. Expected one "
        f"of: {alternatives}. Available branches: {sorted(available)}"
    )


def build_dilepton(tree, level, branch_map=None):
    """Build a Born- or Bare-level dilepton vector.

    Args:
        tree: One Awkward ROOT-tree chunk.
        level: Either ``"Born"`` or ``"Bare"``.
        branch_map: Optional logical-to-physical particle branch mapping.

    Returns:
        Dilepton vector array.

    Raises:
        ValueError: The requested level is unsupported.
    """

    if level not in {"Born", "Bare"}:
        raise ValueError(f"Unsupported lepton level: {level}")
    branches = STANDARD_DILEPTON_BRANCH_MAP if branch_map is None else branch_map
    prefix = level.lower()
    lepton = make_particle_vector(tree[branches[f"{prefix}_lepton"]])
    antilepton = make_particle_vector(
        tree[branches[f"{prefix}_antilepton"]]
    )
    return lepton + antilepton


def build_selected_dileptons(tree, branch_map=None):
    """Build Born and Bare dileptons with one Bare-derived selection.

    Args:
        tree: One Awkward ROOT-tree chunk.
        branch_map: Optional logical-to-physical particle branch mapping.

    Returns:
        Tuple containing Born dileptons, Bare dileptons, and the selection
        mask derived exclusively from the Bare leptons.
    """

    branches = STANDARD_DILEPTON_BRANCH_MAP if branch_map is None else branch_map
    bare_lepton = make_particle_vector(tree[branches["bare_lepton"]])
    bare_antilepton = make_particle_vector(tree[branches["bare_antilepton"]])
    selection = bare_emu_mask(bare_lepton, bare_antilepton)
    return (
        build_dilepton(tree, "Born", branches),
        bare_lepton + bare_antilepton,
        selection,
    )


def build_ww_selected_bare_dileptons(tree):
    """Build Bare dileptons and selection for backward compatibility.

    Args:
        tree: One Awkward ROOT-tree chunk.

    Returns:
        Bare dileptons and their Bare-derived selection mask.
    """

    _, bare_dilepton, selection = build_selected_dileptons(tree)
    return bare_dilepton, selection


def build_ww_inclusive_dilepton(tree, level):
    """Build an inclusive Born- or Bare-level WW dilepton vector.

    Args:
        tree (ak.Array): One chunk of the WW ROOT tree.
        level (str): Either ``"Born"`` or ``"Bare"``.

    Returns:
        ak.Array: Inclusive dilepton vectors with no event selection.

    Raises:
        ValueError: If the requested lepton level is unsupported.
    """

    return build_dilepton(tree, level)


def resolve_ct09mcs_weight_branch(branch_names):
    """Resolve the CT09MCS event-weight branch for NLO or LO LHE output.

    NLO output stores the CT09MCS weight in ``PDF_variation``. The historical
    spelling ``PDFVariation`` remains accepted. LO output stores the same
    reference weight in ``NominalWeight``. When both an NLO branch and
    ``NominalWeight`` are present, the NLO branch takes precedence because
    ``NominalWeight`` is not the PDF reference branch in an NLO file.

    Args:
        branch_names (Iterable[str]): Available top-level ROOT branch names.

    Returns:
        str: Resolved branch name containing the CT09MCS event weight.

    Raises:
        ValueError: If both supported NLO aliases are present.
        KeyError: If neither an NLO nor LO CT09MCS branch is available.
    """

    available = set(branch_names)
    nlo_matches = [
        branch
        for branch in CT09MCS_NLO_BRANCH_ALIASES
        if branch in available
    ]
    if len(nlo_matches) > 1:
        raise ValueError(
            "Multiple NLO CT09MCS branch aliases are present: "
            f"{nlo_matches}."
        )
    if nlo_matches:
        return nlo_matches[0]
    if CT09MCS_LO_BRANCH in available:
        return CT09MCS_LO_BRANCH
    raise KeyError(
        "No CT09MCS weight branch found; expected one of "
        f"{CT09MCS_NLO_BRANCH_ALIASES} for NLO or "
        f"'{CT09MCS_LO_BRANCH}' for LO."
    )

class Parser(argparse.ArgumentParser):
    """ A user input parser for my analysis.

    A user input parser for my analysis.  Parses input files, cross sections,
    and testing flags.

    Attributes:
        args (dict): Dictionary of user inputs.  Derived from sys.argv
        min_num_files (int): The minimum number of input files allowed by the
            parser.

    """

    def __init__(self, sys_args, min_num_files = 1):
        ''' Initialization method of class.

        Initialization method of class.  Performs initial assignment using
        the argparse.ArgumentParser class __init__ method, parses the user
        input arguments, and checks the user input for any errors.

        Args:
        sys_args (list): Input from sys.argv.
        min_num_files (int): The minimum number of input files allowed by the
            parser.

        Returns:
        None

        '''

        argparse.ArgumentParser.__init__(self, description='''Process files
                                        and settings for analysis.''',
                                        prog='program.py',
                                        usage='%(prog)s file1.root'
                                         +' file2.root -c 35.6 37.8 -p')
        self.add_argument('input_files',type=open, nargs='+',
                        help='''The file or files to be anayzed.
                        Input files should be root files.''')
        self.add_argument('-c', '--cross_section', type=float, default=False,
                            nargs='?', help='''The cross section used to
                            normalize histograms in fb.''')
        self.add_argument('-l', '--luminosity', type=float, default=False,
                            nargs='?', help='''Luminosity used to scale the
                            cross-section.  The default units are in fb^-1.
                            This option can be defaulted to False, but will
                            draw an error if the cross-section is specified
                            without a luminosity.''')
        self.add_argument('-t', '--testing', default=True,
                            action='store_true', help='''Flag to indicate if
                            a new output folder should be created for this
                            analysis.  -t means that all plots will go in
                            folder labelled Test.''')
        self.add_argument('-p', '--production', dest='testing',
                            action='store_false', help='''Flag to indicate if
                            a new output folder should be created for this
                            analysis.  -p means that all plots will go in
                            a designated folder.''')
        self.add_argument('-o', '--output', default= "Test",
                            help=''' The name of a folder to
                            store the output in.''')
        self.add_argument('-d', '--debug',
                            action='store_true', default=False,
                            help='''Flag to indicate if
                            the program should be run in debug mode.''')
        self.args = self.parse_args(sys_args)
        self.min_num_files = min_num_files
        self.check_args()
        print(self)

    def __str__(self):
        file_str = "Input Files: \n"
        for file in self.args.input_files:
            file_str += f"    ./{file.name} \n"
        xsection_str = f"Cross Section: {self.args.cross_section} \n"
        lum_string = f"Luminosity : {self.args.luminosity}fb^-1 \n"
        test_str = f"Testing Flag: {self.args.testing} \n"
        output_str = f"Output Folder: {self.args.output} \n"
        debug_str = f"Debug Flag: {self.args.debug}"
        return(file_str+xsection_str+lum_string+test_str+output_str+debug_str)

    def check_args(self):
        ''' Checks self.args input for any potential errors after parsing.

        Checks self.args input for any potential errors after parsing.  This
        may include an incorrect number of files or cross sections given.
        This function is used to call other functions which perform
        individual checks.

        Args:
        None

        Returns:
        None

        '''

        self.check_min_num_files()
        return()

    def check_min_num_files(self):
        ''' Checks that the number of input files is acceptable.

        Checks that the number of input files given is equal to or greater
        than the min_num_files parameter.  If not, an error is raised.

        Args:
        None

        Returns:
        None

        '''

        if (len(self.args.input_files) < self.min_num_files):
            raise RuntimeError(f'''The number of files given is less than the
            the required number of files.  Please give at least
            {self.min_num_files} files as input.''')
        return()

def create_folder_path(folder_name, test_mode_flag):
    ''' Creates a folder in ../dileptonww/Figures/ with the given folder_name.

    Creates a folder in ../dileptonww/Figures/ with the given folder_name.  If
    test_mode_flag is specified the file_name defaults to 'Test'.

    Args:
    file_name (str): Name of the folder to be created.
    test_mode_flag (Bool): Boolean to describe if a test is being called.

    Returns:
        None
    '''

    if test_mode_flag:
        folder_name = 'Test'
    path = find_WW_path() + '/GenLevelStudies/Figures/' + folder_name
    if not os.path.exists(path):
        os.mkdir(path)
    return(path)

def find_WW_path():
    ''' Finds the path to WWProduction the folder within the project.

    Finds the path to WWProduction the folder within the project.  Many paths
    are based upon where this folder is located.

    Args:
    None

    Returns:
    path (str): Path to WWProduciton folder.
    '''

    cwd_list = os.getcwd().split('/')
    WW_index = len(cwd_list) - tuple(reversed(cwd_list)).index("WWProduction")
    path = '/'.join(cwd_list[:WW_index])
    return(path)

def calculate_hist_stats(hist):
    ''' Calculate count, mean, and variance for a numpy histogram.

    Calculate count, mean, and variance of the given histogram using the
    histogram, not the data in the histogram.

    Args:
    hist (np.array): A numpy histogram that represents some dataset.
    bins (np.array): The bin edge placements for hist.

    Returns:
    hist_count (float): The number of samples in hist.
    hist_mean (float): The average value of hist.
    hist_variance (float): The variance of the samples in hist.

    Raise:
    Warning: If a histogram has no entries in it.
    '''

    hist_count = hist.sum().value
    hist_mids = 0.5*(hist.axes[0].edges[1:] + hist.axes[0].edges[:-1])
    if hist_count == 0:
        warnings.warn(f"Histogram has no entries in it:", stacklevel=3)
        return(0, 0, 0)
    else:
        hist_mean = np.average(hist_mids, weights=(hist.view().value/hist_count))
        hist_var = np.sqrt(np.average((hist_mids - hist_mean)**2,
                        weights=(hist.view().value/hist_count)))
        return(hist_count, hist_mean, hist_var)


def create_stair(hist, title, yscale='linear', luminosity=False, normalize=False, **kwargs):
    ''' Plots a 1D BH histogram and saves it.

    Plots a 1D BH histogram, and saves it to
    a file.  The file name will be derived from the title of the histogram.
    Ex: create_stair(array1, 'Histogram 1', yscale='log')

    Args:
    hist (bh.Histogram): A histogram from the boosted histogram package.
    title (str): The title of the new histogram.
    yscale (str): The type of scale used for the yaxis of this histogram.
        Should be either 'linear' or 'log'.
    luminosity (float): Adds a luminosity texbox with input luminosity in the
        text.  Default unit is fb^-1.
    **kwargs:  Any additional keyword arguments are fed into the matplotlib
        hist function.

    Returns:
    None

    '''

    # Load style sheet
    plt.style.use(hep.style.LHCb2)  # or ATLAS/LHCb2

    fig, axs = plt.subplots()
    plt.subplots_adjust(top=0.85)
    if normalize:
        hist_vals_array = hist.view().value / hist.view().value.sum()
        hist_errs_array = np.sqrt(hist.view().variance) / hist.view().value.sum()
    else:
        hist_vals_array = hist.view().value
        hist_errs_array = np.sqrt(hist.view().variance)
    axs.bar(
        hist.axes[0].centers,
        hist_vals_array,
        width = hist.axes[0].widths,
        yerr = hist_errs_array,
        fill = False,
        **kwargs
        )
    hist_count, hist_mean, hist_var = calculate_hist_stats(hist)
    axs.set_yscale(yscale)
    axs.set_title(title)
    fig_string = (f"Statistics:\n"
                  f"Count: {hist_count:.2f}\n"
                  f"Mean:  {hist_mean:.2f}\n"
                  f"Sigma: {hist_var:.2f}")
    axs.text(0.8, 1.02, fig_string, transform=axs.transAxes,
              bbox=dict(facecolor='none', edgecolor='0.7', pad=3.0))
    if luminosity:
        axs.text(0, 1.01, r"$\mathcal{L} = " + f"{luminosity}" + "fb^{-1}$",
                transform=axs.transAxes, fontsize=12)
    # Slightly fancy to remove whitespace
    save_str = ''.join(title.split())
    plt.savefig(save_str + '.png')
    plt.close()

def create_stacked_stair(hist_list, title, label_list, yscale='linear', luminosity = False, normalize=False, **kwargs):
    '''Stacks several 1D BH histograms into a single plot.

    Stacks several 1D BH histograms into a single plot, and saves it to
    a file.  The file name will be derived from the title of the histogram.
    Ex: create_stacked_stair([hist1, hist2], 'Histogram 1', ["hist1", "hist2"],
                            yscale='log', luminosity=5.4, normalize=False)

    Args:
    hist_list list[bh.Histogram]: A list of histograms from the boosted
        histogram package.
    title (str): The title of the new histogram.
    label_list list[str]: A list of strings for the legend of the plot.  The
        number of histograms in hist_list should match the labels here.
    yscale (str): The type of scale used for the yaxis of this histogram.
        Should be either 'linear' or 'log'.
    normalize (bool): Boolean to decide if the histograms should be normalized.
        If yes, they are normalized to their own sum.
    luminosity (float): Adds a luminosity texbox with input luminosity in the
        text.  Default unit is fb^-1.
    **kwargs:  Any additional keyword arguments are fed into the matplotlib
        stair function.

    Returns:
    None

    '''

    logging.debug(
        "Arguments given to create_stacked_hist: \n"
        + f"Histograms: {hist_list}\n"
        + f"Title: {title}\n"
        + f"Label List: {label_list}\n"
        + f"yscale: {yscale}\n"
        + f"Luminosity: {luminosity}\n"
        + f"Normalize: {normalize}\n"
        + f"kwargs: {kwargs}")
    fig, axs = plt.subplots()
    plt.subplots_adjust(top=0.85)
    for index, hist in enumerate(hist_list):
        if normalize:
            hist_sum = hist.view().value.sum()
            axs.stairs(hist.view().value / hist_sum, edges=hist.axes[0].edges,
                        label=label_list[index], **kwargs)
        else:
            axs.stairs(hist.view().value, edges=hist.axes[0].edges,
                        label=label_list[index], **kwargs)
    if luminosity:
        axs.text(0.8, 1.01, r"$\mathcal{L} = " + f"{luminosity}" + "fb^{-1}$",
                transform=axs.transAxes, fontsize=12)
    ymax = max([max(hist.view().value) for hist in hist_list])
    axs.set_yscale(yscale)
    axs.set_ylim((0, 1.15*ymax))
    # axs.set_title(title)
    hist_handles, hist_labels = axs.get_legend_handles_labels()
    axs.legend(hist_handles, hist_labels)
    # Slightly fancy to remove whitespace
    save_str = ''.join(title.split())
    fig.savefig(save_str + '.png')
    plt.close()

def plot_2dhist(hist, hist_name,
    yscale='linear', luminosity=False, normalize=False,
    **kwargs
    ):

    if normalize:
        norm_factor = np.sum(hist.view().value)
    else:
        norm_factor = 1
    colormesh = plt.pcolormesh(
        hist.axes[0].edges,
        hist.axes[1].edges,
        hist.view().value.T / norm_factor,
        **kwargs
    )
    colorbar = plt.colorbar(colormesh)
    plt.title(hist_name)
    plt.yscale(yscale)
    if luminosity:
        plt.text(0, 1.01, r"$\mathcal{L} = " + f"{luminosity}" + "fb^{-1}$",
            transform=plt.transAxes, fontsize=24)
    save_str = ''.join((hist_name + "_" + yscale).split())
    plt.savefig(save_str + '.png')
    plt.close()


def get_index(flattened_index, size_tuple):
    index_list = [0] * len(size_tuple)
    for dim in range(len(size_tuple)-1):
        #  This won't work in three dimensions.
        #  I will need to divide the flattened index by the skipped
        #  size dimensions.
        index_list[dim] = int(flattened_index / np.prod(size_tuple[dim+1:]))
    index_list[-1] = int(flattened_index % size_tuple[-1])
    return(tuple(index_list))

def multiply_bh_histograms(num_hist, denom_hist, error_type="uncorrelated"):
    """ Multiplies two bh histograms.

    Multiplies two bh histograms, assuming the same binning scheme, binwise.
    Error propogation can be specified through the error_type parameter.

    Args:
        num_hist (bh.histogram): Numerator histogram.
        denom_hist (bh.histogram): Denominator histogram.
        error_type (str): The type of error propogation to be used.  The
            current options are: uncorrelated and pass-through.
            Pass-through refers to dividing the existing variance by the
            denominator histogram value.

    Returns:
        div_hist (bh.histogram): num_hist * denom_hist
    """

    div_hist = num_hist.copy()
    original_shape = div_hist.view().shape
    # div_hist.reset()
    # div_hist.view().reshape(len(div_hist.view().flatten()))
    grouped_array = zip(
        range(len(div_hist.view().flatten().value)),
        num_hist.view().flatten().value,
        denom_hist.view().flatten().value,
        num_hist.view().flatten().variance,
        denom_hist.view().flatten().variance
    )
    for (index, num_value, denom_value, num_var, denom_var) in grouped_array:
        index_list = get_index(index, original_shape)
        if ((num_value == 0) | (denom_value == 0)):
            div_hist[index_list] = [0, 0]
            continue
        div_value = num_value * denom_value
        if error_type == "uncorrelated":
            div_var = np.square(
                np.abs(num_value * denom_value)
                * np.sqrt(
                    (np.sqrt(num_var) / num_value)**2
                    + (np.sqrt(denom_var) / denom_value)**2
                )
            )
        elif error_type == "pass_through":
        # Here the denominator is squared so that the error sqrt(var) is set to the
        # square root of the original variance divided by the denominator value.
            div_var = num_var / np.square(denom_value)
        else:
            raise RuntimeError(f"Error type not found: {error_type}")
        div_hist[index_list] = [div_value, div_var]
    # div_hist.view().reshape(original_shape)
    return(div_hist)

def divide_bh_histograms(num_hist, denom_hist, error_type="uncorrelated"):
    """Divide compatible weighted histograms bin by bin.

    Zero-denominator bins are undefined and are stored as NaN in both value
    and variance, which makes plotting code leave a visible gap. Underflow and
    overflow bins are calculated as well as regular bins.

    Args:
        num_hist: Numerator Boost histogram with weighted storage.
        denom_hist: Denominator histogram with the same axes.
        error_type: ``"uncorrelated"``, ``"binomial"``, or
            ``"pass_through"``.

    Returns:
        Weighted histogram containing ``num_hist / denom_hist``.

    Raises:
        ValueError: Histogram axes differ or an error model is unsupported.
    """

    validate_matching_histogram_axes(num_hist, denom_hist)
    if error_type not in {"uncorrelated", "binomial", "pass_through"}:
        raise ValueError(f"Error type not found: {error_type}")

    numerator = np.asarray(num_hist.values(flow=True), dtype=float)
    denominator = np.asarray(denom_hist.values(flow=True), dtype=float)
    numerator_variance = np.asarray(num_hist.variances(flow=True), dtype=float)
    denominator_variance = np.asarray(
        denom_hist.variances(flow=True),
        dtype=float,
    )
    valid = denominator != 0
    values = np.full_like(numerator, np.nan, dtype=float)
    variances = np.full_like(numerator, np.nan, dtype=float)
    values[valid] = numerator[valid] / denominator[valid]

    if error_type == "uncorrelated":
        variances[valid] = (
            numerator_variance[valid] / np.square(denominator[valid])
            + np.square(numerator[valid])
            * denominator_variance[valid]
            / np.power(denominator[valid], 4)
        )
    elif error_type == "pass_through":
        variances[valid] = numerator_variance[valid] / np.square(
            denominator[valid]
        )
    else:
        binomial_variance = (
            numerator[valid]
            * (1.0 - numerator[valid] / denominator[valid])
            / np.square(denominator[valid])
        )
        variances[valid] = np.where(
            binomial_variance >= 0,
            binomial_variance,
            np.nan,
        )

    if np.any(~valid):
        warnings.warn(
            "Histogram ratio is undefined in bins with zero denominator; "
            "those bins are stored as NaN.",
            RuntimeWarning,
        )
    output = num_hist.copy()
    output.view(flow=True).value[...] = values
    output.view(flow=True).variance[...] = variances
    return output

def calc_pdf_mc_envelope(
    hist_dict,
    central_key="PDFMember0Weight",
    lower_replica=16,
    upper_replica=84,
):
    """Build an ordered Monte Carlo replica confidence interval.

    Replicas are sorted independently in every histogram bin. The requested
    ranks are one-indexed, so the defaults select the 16th and 84th members of
    a 100-replica ensemble. Statistical variances are copied from the central
    histogram and are not repurposed to store the PDF uncertainty.

    Args:
        hist_dict (dict[str, bh.Histogram]): Histograms keyed by PDF member.
        central_key (str): Key for the central PDF member.
        lower_replica (int): One-indexed rank of the lower interval member.
        upper_replica (int): One-indexed rank of the upper interval member.

    Returns:
        tuple[bh.Histogram, bh.Histogram, bh.Histogram]: Central, lower, and
        upper histograms.

    Raises:
        KeyError: If the requested central member is absent.
        ValueError: If replica ranks are invalid or insufficient.
    """

    replica_keys = _ordered_pdf_member_keys(hist_dict, central_key)
    if lower_replica < 1 or upper_replica < lower_replica:
        raise ValueError("PDF replica ranks must satisfy 1 <= lower <= upper.")
    if len(replica_keys) < upper_replica:
        raise ValueError(
            f"Need at least {upper_replica} PDF replicas, found "
            f"{len(replica_keys)}."
        )

    member_values = np.stack(
        [hist_dict[central_key].view(flow=True).value]
        + [hist_dict[key].view(flow=True).value for key in replica_keys],
        axis=0,
    )
    central_values, lower_values, upper_values = calc_pdf_mc_envelope_values(
        member_values,
        lower_replica=lower_replica,
        upper_replica=upper_replica,
    )
    return _pdf_band_histograms(
        hist_dict[central_key],
        lower_values,
        upper_values,
    )


def calc_pdf_mc_envelope_values(
    member_values,
    lower_replica=16,
    upper_replica=84,
):
    """Calculate an ordered Monte Carlo interval from member-value arrays.

    Member zero is the central prediction. Remaining rows are replicas and
    are ordered independently along every trailing array dimension.

    Args:
        member_values (np.ndarray): Values with PDF member on axis zero.
        lower_replica (int): One-indexed rank of the lower replica.
        upper_replica (int): One-indexed rank of the upper replica.

    Returns:
        tuple[np.ndarray, np.ndarray, np.ndarray]: Central, lower, and upper
        values.

    Raises:
        ValueError: If the input shape or requested ranks are invalid.
    """

    values = _validate_pdf_member_values(member_values)
    replicas = values[1:]
    if lower_replica < 1 or upper_replica < lower_replica:
        raise ValueError("PDF replica ranks must satisfy 1 <= lower <= upper.")
    if len(replicas) < upper_replica:
        raise ValueError(
            f"Need at least {upper_replica} PDF replicas, found "
            f"{len(replicas)}."
        )
    ordered_values = np.sort(replicas, axis=0)
    return (
        values[0].copy(),
        ordered_values[lower_replica - 1].copy(),
        ordered_values[upper_replica - 1].copy(),
    )


def calc_pdf_mc_cross_section_interval(
    hist_dict,
    central_key="PDFMember0",
    lower_replica=16,
    upper_replica=84,
):
    """Calculate an integrated ordered-replica confidence interval.

    Each PDF-member histogram is integrated, including flow bins, before the
    replica totals are ordered. This is intentionally distinct from summing
    the limits of a bin-by-bin confidence band, whose replica ordering may
    differ between bins.

    Args:
        hist_dict (dict[str, bh.Histogram]): Histograms keyed by PDF member.
        central_key (str): Key for the central PDF member.
        lower_replica (int): One-indexed rank of the lower interval member.
        upper_replica (int): One-indexed rank of the upper interval member.

    Returns:
        tuple[float, float, float]: Central, lower, and upper integrated
        cross-section values.

    Raises:
        KeyError: If the requested central member is absent.
        ValueError: If replica ranks are invalid or insufficient.
    """

    replica_keys = _ordered_pdf_member_keys(hist_dict, central_key)
    if lower_replica < 1 or upper_replica < lower_replica:
        raise ValueError("PDF replica ranks must satisfy 1 <= lower <= upper.")
    if len(replica_keys) < upper_replica:
        raise ValueError(
            f"Need at least {upper_replica} PDF replicas, found "
            f"{len(replica_keys)}."
        )

    member_values = np.stack(
        [hist_dict[central_key].view(flow=True).value]
        + [hist_dict[key].view(flow=True).value for key in replica_keys],
        axis=0,
    )
    return calc_pdf_mc_cross_section_interval_values(
        member_values,
        lower_replica=lower_replica,
        upper_replica=upper_replica,
    )


def calc_pdf_mc_cross_section_interval_values(
    member_values,
    lower_replica=16,
    upper_replica=84,
):
    """Calculate an ordered interval from integrated member-value arrays.

    Args:
        member_values (np.ndarray): Values with PDF member on axis zero and
            histogram bins on the remaining axes, including flow bins when
            applicable.
        lower_replica (int): One-indexed rank of the lower replica.
        upper_replica (int): One-indexed rank of the upper replica.

    Returns:
        tuple[float, float, float]: Central, lower, and upper integrated
        values.
    """

    values = _validate_pdf_member_values(member_values)
    member_totals = values.reshape(len(values), -1).sum(axis=1)
    central, lower, upper = calc_pdf_mc_envelope_values(
        member_totals[:, np.newaxis],
        lower_replica=lower_replica,
        upper_replica=upper_replica,
    )
    return float(central[0]), float(lower[0]), float(upper[0])


def calc_pdf_mc_stddev(hist_dict, central_key="PDFMember0"):
    """Build a symmetric 68% CL band from Monte Carlo replicas.

    The central histogram is taken from ``central_key``. All remaining PDF
    members are treated as replicas, and their sample standard deviation is
    calculated bin by bin with one degree of freedom removed.

    Args:
        hist_dict (dict[str, bh.Histogram]): Histograms keyed by PDF member.
        central_key (str): Key for the central PDF member.

    Returns:
        tuple[bh.Histogram, bh.Histogram, bh.Histogram]: Central, central minus
        one replica standard deviation, and central plus one replica standard
        deviation.

    Raises:
        KeyError: If the requested central member is absent.
        ValueError: If fewer than two replica members are available.
    """

    replica_keys = _ordered_pdf_member_keys(hist_dict, central_key)
    if len(replica_keys) < 2:
        raise ValueError(
            "At least two PDF replicas are required for a sample standard "
            "deviation."
        )
    member_values = np.stack(
        [hist_dict[central_key].view(flow=True).value]
        + [hist_dict[key].view(flow=True).value for key in replica_keys],
        axis=0,
    )
    central_values, lower_values, upper_values = calc_pdf_mc_stddev_values(
        member_values
    )
    return _pdf_band_histograms(
        hist_dict[central_key],
        lower_values,
        upper_values,
    )


def calc_pdf_mc_stddev_values(member_values):
    """Calculate a replica sample-standard-deviation interval from arrays.

    Args:
        member_values (np.ndarray): Values with central member zero followed
            by replica members on axis zero.

    Returns:
        tuple[np.ndarray, np.ndarray, np.ndarray]: Central, lower, and upper
        values.

    Raises:
        ValueError: If fewer than two replicas are supplied.
    """

    values = _validate_pdf_member_values(member_values)
    replicas = values[1:]
    if len(replicas) < 2:
        raise ValueError(
            "At least two PDF replicas are required for a sample standard "
            "deviation."
        )
    pdf_sigma = np.std(replicas, axis=0, ddof=1)
    central = values[0].copy()
    return central, central - pdf_sigma, central + pdf_sigma


def calc_pdf_symmetric_hessian(
    hist_dict,
    central_key="PDFMember0",
    confidence_scale=1.0,
):
    """Build a symmetric Hessian PDF confidence interval.

    Error members are ordered numerically and paired as ``(1, 2)``, ``(3, 4)``,
    and so on. The symmetric uncertainty is half the quadrature sum of each
    pair difference. ``confidence_scale`` converts the native error-set
    confidence level to the desired confidence level.

    Args:
        hist_dict (dict[str, bh.Histogram]): Histograms keyed by PDF member.
        central_key (str): Key for the central PDF member.
        confidence_scale (float): Multiplicative confidence-level conversion.

    Returns:
        tuple[bh.Histogram, bh.Histogram, bh.Histogram]: Central, lower, and
        upper symmetric-Hessian histograms.

    Raises:
        KeyError: If the requested central member is absent.
        ValueError: If the error-member count is zero or odd, or if the
        confidence scale is not positive.
    """

    error_keys = _ordered_pdf_member_keys(hist_dict, central_key)
    if not error_keys or len(error_keys) % 2 != 0:
        raise ValueError(
            "Symmetric Hessian PDF sets require a nonzero even number of "
            "error members."
        )
    if confidence_scale <= 0:
        raise ValueError("The Hessian confidence scale must be positive.")

    member_values = np.stack(
        [hist_dict[central_key].view(flow=True).value]
        + [hist_dict[key].view(flow=True).value for key in error_keys],
        axis=0,
    )
    central_values, lower_values, upper_values = (
        calc_pdf_symmetric_hessian_values(
            member_values,
            confidence_scale=confidence_scale,
        )
    )
    return _pdf_band_histograms(
        hist_dict[central_key],
        lower_values,
        upper_values,
    )


def calc_pdf_symmetric_hessian_values(member_values, confidence_scale=1.0):
    """Calculate a paired symmetric-Hessian interval from member arrays.

    Args:
        member_values (np.ndarray): Values with central member zero followed
            by paired positive and negative eigenvector members.
        confidence_scale (float): Multiplicative confidence-level conversion.

    Returns:
        tuple[np.ndarray, np.ndarray, np.ndarray]: Central, lower, and upper
        values.

    Raises:
        ValueError: If the error-member count is zero or odd, or the scale is
            not positive.
    """

    values = _validate_pdf_member_values(member_values)
    errors = values[1:]
    if not len(errors) or len(errors) % 2 != 0:
        raise ValueError(
            "Symmetric Hessian PDF sets require a nonzero even number of "
            "error members."
        )
    if confidence_scale <= 0:
        raise ValueError("The Hessian confidence scale must be positive.")
    pair_differences = errors[0::2] - errors[1::2]
    pdf_sigma = (
        0.5
        * np.sqrt(np.sum(np.square(pair_differences), axis=0))
        * confidence_scale
    )
    central = values[0].copy()
    return central, central - pdf_sigma, central + pdf_sigma


def calc_pdf_asymmetric_hessian(
    hist_dict,
    central_key="PDFMember0",
    confidence_scale=1.0,
):
    """Build an asymmetric Hessian PDF confidence interval.

    For every eigenvector pair, the largest upward and downward deviations
    from the central member are selected independently. The selected
    deviations are then combined in quadrature.

    Args:
        hist_dict (dict[str, bh.Histogram]): Histograms keyed by PDF member.
        central_key (str): Key for the central PDF member.
        confidence_scale (float): Multiplicative confidence-level conversion.

    Returns:
        tuple[bh.Histogram, bh.Histogram, bh.Histogram]: Central, lower, and
        upper asymmetric-Hessian histograms.

    Raises:
        KeyError: If the requested central member is absent.
        ValueError: If the error-member count is zero or odd, or if the
        confidence scale is not positive.
    """

    error_keys = _ordered_pdf_member_keys(hist_dict, central_key)
    member_values = np.stack(
        [hist_dict[central_key].view(flow=True).value]
        + [hist_dict[key].view(flow=True).value for key in error_keys],
        axis=0,
    )
    _, lower_values, upper_values = calc_pdf_asymmetric_hessian_values(
        member_values,
        confidence_scale=confidence_scale,
    )
    return _pdf_band_histograms(
        hist_dict[central_key],
        lower_values,
        upper_values,
    )


def calc_pdf_asymmetric_hessian_values(member_values, confidence_scale=1.0):
    """Calculate asymmetric Hessian limits from paired member arrays.

    For each pair ``(X_i^+, X_i^-)``, the upward contribution is
    ``max(X_i^+ - X_0, X_i^- - X_0, 0)`` and the downward contribution is
    ``max(X_0 - X_i^+, X_0 - X_i^-, 0)``. Contributions are combined in
    quadrature along the PDF-member axis.

    Args:
        member_values (np.ndarray): Values with central member zero followed
            by paired positive and negative eigenvector members.
        confidence_scale (float): Multiplicative confidence-level conversion.

    Returns:
        tuple[np.ndarray, np.ndarray, np.ndarray]: Central, lower, and upper
        values.

    Raises:
        ValueError: If the error-member count is zero or odd, or the scale is
            not positive.
    """

    values = _validate_pdf_member_values(member_values)
    errors = values[1:]
    if not len(errors) or len(errors) % 2 != 0:
        raise ValueError(
            "Asymmetric Hessian PDF sets require a nonzero even number of "
            "error members."
        )
    if confidence_scale <= 0:
        raise ValueError("The Hessian confidence scale must be positive.")

    central = values[0].copy()
    positive_members = errors[0::2]
    negative_members = errors[1::2]
    upward_components = np.maximum.reduce(
        [
            positive_members - central,
            negative_members - central,
            np.zeros_like(positive_members),
        ]
    )
    downward_components = np.maximum.reduce(
        [
            central - positive_members,
            central - negative_members,
            np.zeros_like(positive_members),
        ]
    )
    upward_error = (
        np.sqrt(np.sum(np.square(upward_components), axis=0))
        * confidence_scale
    )
    downward_error = (
        np.sqrt(np.sum(np.square(downward_components), axis=0))
        * confidence_scale
    )
    return central, central - downward_error, central + upward_error


def calc_pdf_normalization_factor(reference_values, general_values):
    """Calculate the binwise general-to-reference normalization factor.

    Args:
        reference_values (np.ndarray): CT09MCS weighted bin values.
        general_values (np.ndarray): General constant-weight bin values.

    Returns:
        np.ndarray: ``general_values / reference_values`` with zero in bins
        whose reference is zero.

    Raises:
        ValueError: If the arrays have different shapes.
    """

    reference = np.asarray(reference_values, dtype=float)
    general = np.asarray(general_values, dtype=float)
    if reference.shape != general.shape:
        raise ValueError(
            "Reference and general PDF histograms must have matching bins."
        )
    factor = np.zeros_like(reference)
    np.divide(general, reference, out=factor, where=reference != 0)
    undefined = (reference == 0) & (general != 0)
    if np.any(undefined):
        warnings.warn(
            "CT09MCS reference is zero in bins with nonzero general content; "
            "normalized PDF values in those bins are set to zero.",
            RuntimeWarning,
        )
    return factor


def calc_pdf_histogram_normalization_factor(reference_hist, general_hist):
    """Calculate a PDF normalization factor from axis-compatible histograms.

    Flow bins are included. The explicit axis check prevents equally sized
    but differently binned histograms from being combined silently.

    Args:
        reference_hist (bh.Histogram): Raw CT09MCS weighted histogram.
        general_hist (bh.Histogram): General constant-weight histogram.

    Returns:
        np.ndarray: General-to-reference factor including flow bins.

    Raises:
        ValueError: If histogram dimensions or axis edges differ.
    """

    if len(reference_hist.axes) != len(general_hist.axes):
        raise ValueError("Reference and general histogram axes must match.")
    for reference_axis, general_axis in zip(
        reference_hist.axes,
        general_hist.axes,
    ):
        if not np.array_equal(reference_axis.edges, general_axis.edges):
            raise ValueError("Reference and general histogram axes must match.")
    return calc_pdf_normalization_factor(
        reference_hist.view(flow=True).value,
        general_hist.view(flow=True).value,
    )


def normalize_pdf_band_values(central, lower, upper, normalization_factor):
    """Apply one normalization factor to a PDF confidence band.

    Args:
        central (np.ndarray): Central PDF values.
        lower (np.ndarray): Lower PDF confidence limits.
        upper (np.ndarray): Upper PDF confidence limits.
        normalization_factor (np.ndarray): Binwise normalization factor.

    Returns:
        tuple[np.ndarray, np.ndarray, np.ndarray]: Normalized central, ordered
        lower, and ordered upper values.

    Raises:
        ValueError: If any input shape differs.
    """

    central_values = np.asarray(central, dtype=float)
    lower_values = np.asarray(lower, dtype=float)
    upper_values = np.asarray(upper, dtype=float)
    factor = np.asarray(normalization_factor, dtype=float)
    if not (
        central_values.shape
        == lower_values.shape
        == upper_values.shape
        == factor.shape
    ):
        raise ValueError("PDF band values and normalization factors must match.")
    normalized_central = central_values * factor
    first_limit = lower_values * factor
    second_limit = upper_values * factor
    return (
        normalized_central,
        np.minimum(first_limit, second_limit),
        np.maximum(first_limit, second_limit),
    )


def validate_matching_histogram_axes(*histograms):
    """Require every histogram to have identical dimensional axes.

    Args:
        *histograms (bh.Histogram): Histograms to compare.

    Raises:
        ValueError: If dimensions or any axis edges differ.
    """

    if len(histograms) < 2:
        return
    reference = histograms[0]
    for histogram in histograms[1:]:
        if len(reference.axes) != len(histogram.axes):
            raise ValueError("Histogram dimensions must match.")
        for reference_axis, candidate_axis in zip(
            reference.axes,
            histogram.axes,
        ):
            if not np.array_equal(reference_axis.edges, candidate_axis.edges):
                raise ValueError("Histogram axes must match.")


def calc_ratio_normalized_variations(
    member_values,
    central_values,
    target_values,
):
    """Normalize variation members to a target central distribution.

    Calculates ``member / central * target`` for every member and bin. This
    is suitable for scale variations after the target distribution has been
    normalized independently. Bins whose central value is zero are set to
    zero, including every variation member in that bin.

    Args:
        member_values (np.ndarray): Variation-member values with shape
            ``(members, bins)``.
        central_values (np.ndarray): Central variation values by bin.
        target_values (np.ndarray): Desired central distribution by bin.

    Returns:
        np.ndarray: Normalized variation predictions with the same shape as
        ``member_values``.

    Raises:
        ValueError: If the inputs are malformed or have incompatible bins.
    """

    members = np.asarray(member_values, dtype=float)
    central = np.asarray(central_values, dtype=float)
    target = np.asarray(target_values, dtype=float)
    if members.ndim != 2 or members.shape[0] == 0:
        raise ValueError("Scale variations must be a nonempty 2D array.")
    if central.ndim != 1 or target.ndim != 1:
        raise ValueError("Central and target scale values must be 1D arrays.")
    if members.shape[1] != central.shape[0] or central.shape != target.shape:
        raise ValueError("Scale variation and target bins must match.")

    normalization = np.zeros_like(central)
    np.divide(target, central, out=normalization, where=central != 0)
    undefined = (central == 0) & (
        (target != 0) | np.any(members != 0, axis=0)
    )
    if np.any(undefined):
        warnings.warn(
            "Central scale weight is zero in bins with nonzero content; "
            "normalized scale predictions in those bins are set to zero.",
            RuntimeWarning,
        )
    return members * normalization[np.newaxis, :]


def calc_ratio_normalized_variation_variances(
    member_values,
    member_variances,
    central_values,
    central_variances,
    target_values,
    target_variances,
    central_index,
):
    """Propagate statistical variances for ratio-normalized variations.

    Each member is normalized as ``member / central * target``. The three
    inputs are treated as statistically independent, matching the existing
    central-prediction approximation. The central member is handled exactly:
    its ratio cancels, so its normalized variance is the target variance.

    Args:
        member_values: Variation values shaped ``(members, bins)``.
        member_variances: Sum-of-squared-weight variances with the same shape.
        central_values: Raw central-variation values by bin.
        central_variances: Raw central-variation variances by bin.
        target_values: Target central prediction by bin.
        target_variances: Target central statistical variances by bin.
        central_index: Row corresponding to the central variation.

    Returns:
        Propagated normalized-member variances shaped ``(members, bins)``.

    Raises:
        ValueError: Inputs have incompatible shapes or an invalid central row.
    """

    members = np.asarray(member_values, dtype=float)
    member_vars = np.asarray(member_variances, dtype=float)
    central = np.asarray(central_values, dtype=float)
    central_vars = np.asarray(central_variances, dtype=float)
    target = np.asarray(target_values, dtype=float)
    target_vars = np.asarray(target_variances, dtype=float)
    if members.ndim != 2 or members.shape[0] == 0:
        raise ValueError("Scale variations must be a nonempty 2D array.")
    if member_vars.shape != members.shape:
        raise ValueError("Scale values and variances must have matching shapes.")
    one_dimensional = (central, central_vars, target, target_vars)
    if any(array.ndim != 1 for array in one_dimensional):
        raise ValueError("Central and target scale inputs must be 1D arrays.")
    if any(array.shape != central.shape for array in one_dimensional[1:]):
        raise ValueError("Central and target scale bins must match.")
    if members.shape[1] != central.shape[0]:
        raise ValueError("Scale variation and target bins must match.")
    if central_index < 0 or central_index >= members.shape[0]:
        raise ValueError("Central scale-member index is out of range.")

    variances = np.zeros_like(member_vars)
    valid = central != 0
    variances[:, valid] = (
        np.square(target[valid] / central[valid])
        * member_vars[:, valid]
        + np.square(
            members[:, valid]
            * target[valid]
            / np.square(central[valid])
        )
        * central_vars[valid]
        + np.square(members[:, valid] / central[valid])
        * target_vars[valid]
    )
    variances[central_index, valid] = target_vars[valid]
    return variances


def calc_variation_envelope_values(normalized_member_values):
    """Calculate binwise lower and upper limits across variation members.

    Args:
        normalized_member_values (np.ndarray): Array shaped
            ``(members, bins)``.

    Returns:
        tuple[np.ndarray, np.ndarray]: Per-bin lower and upper envelopes.

    Raises:
        ValueError: If the member array is empty or not two-dimensional.
    """

    members = np.asarray(normalized_member_values, dtype=float)
    if members.ndim != 2 or members.shape[0] == 0:
        raise ValueError("Scale variations must be a nonempty 2D array.")
    return np.min(members, axis=0), np.max(members, axis=0)


def calc_variation_envelope_variances(
    normalized_member_values,
    normalized_member_variances,
):
    """Select variances from the members defining each envelope edge.

    Args:
        normalized_member_values: Member predictions shaped ``(members, bins)``.
        normalized_member_variances: Propagated variances with the same shape.

    Returns:
        Lower- and upper-envelope variances selected bin by bin.

    Raises:
        ValueError: Inputs are empty, not two-dimensional, or mismatched.
    """

    values = np.asarray(normalized_member_values, dtype=float)
    variances = np.asarray(normalized_member_variances, dtype=float)
    if values.ndim != 2 or values.shape[0] == 0:
        raise ValueError("Scale variations must be a nonempty 2D array.")
    if variances.shape != values.shape:
        raise ValueError("Scale values and variances must have matching shapes.")
    lower_indices = np.argmin(values, axis=0)
    upper_indices = np.argmax(values, axis=0)
    lower = np.take_along_axis(
        variances,
        lower_indices[np.newaxis, :],
        axis=0,
    )[0]
    upper = np.take_along_axis(
        variances,
        upper_indices[np.newaxis, :],
        axis=0,
    )[0]
    return lower, upper


def calc_coherent_variation_interval_values(
    normalized_member_values,
    central_index,
):
    """Calculate an inclusive envelope from coherent variation members.

    Each member is integrated over all supplied bins before ordering. This
    avoids constructing an unphysical inclusive bound by combining different
    winning scale choices in different bins.

    Args:
        normalized_member_values (np.ndarray): Array shaped
            ``(members, bins)``, including flow bins when desired.
        central_index (int): Row containing the central scale choice.

    Returns:
        tuple[float, float, float]: Central, lower, and upper inclusive values.

    Raises:
        ValueError: If the member array is malformed or the index is invalid.
    """

    members = np.asarray(normalized_member_values, dtype=float)
    if members.ndim != 2 or members.shape[0] == 0:
        raise ValueError("Scale variations must be a nonempty 2D array.")
    if central_index < 0 or central_index >= members.shape[0]:
        raise ValueError("Central scale-member index is out of range.")
    totals = np.sum(members, axis=1)
    return (
        float(totals[central_index]),
        float(np.min(totals)),
        float(np.max(totals)),
    )


def calc_uncorrelated_pdf_normalization(
    pdf_values,
    pdf_variances,
    reference_values,
    reference_variances,
    general_values,
    general_variances,
):
    """Normalize PDF values with an uncorrelated statistical approximation.

    Calculates ``pdf / reference * general`` and propagates the three input
    variances as independent. This deliberately does not model the same-event
    correlations between the inputs.

    Args:
        pdf_values (np.ndarray): Central PDF weighted values.
        pdf_variances (np.ndarray): Central PDF sum-of-squared weights.
        reference_values (np.ndarray): CT09MCS weighted values.
        reference_variances (np.ndarray): CT09MCS statistical variances.
        general_values (np.ndarray): General constant-weight values.
        general_variances (np.ndarray): General statistical variances.

    Returns:
        tuple[np.ndarray, np.ndarray]: Normalized values and variances.

    Raises:
        ValueError: If input shapes differ.
    """

    arrays = [
        np.asarray(item, dtype=float)
        for item in (
            pdf_values,
            pdf_variances,
            reference_values,
            reference_variances,
            general_values,
            general_variances,
        )
    ]
    if len({item.shape for item in arrays}) != 1:
        raise ValueError("All PDF normalization arrays must have matching bins.")
    pdf, pdf_var, reference, reference_var, general, general_var = arrays
    valid = reference != 0
    values = np.zeros_like(pdf)
    variances = np.zeros_like(pdf)
    values[valid] = pdf[valid] * general[valid] / reference[valid]
    variances[valid] = (
        np.square(general[valid] / reference[valid]) * pdf_var[valid]
        + np.square(pdf[valid] * general[valid] / np.square(reference[valid]))
        * reference_var[valid]
        + np.square(pdf[valid] / reference[valid]) * general_var[valid]
    )
    return values, variances


def calc_uncorrelated_ratio_values(
    numerator_values,
    numerator_variances,
    denominator_values,
    denominator_variances,
):
    """Calculate a ratio with independent statistical uncertainties.

    Args:
        numerator_values (np.ndarray): Numerator bin values.
        numerator_variances (np.ndarray): Numerator bin variances.
        denominator_values (np.ndarray): Denominator bin values.
        denominator_variances (np.ndarray): Denominator bin variances.

    Returns:
        tuple[np.ndarray, np.ndarray]: Ratio values and variances. Bins with a
        zero denominator are set to zero.

    Raises:
        ValueError: If input shapes differ.
    """

    arrays = [
        np.asarray(item, dtype=float)
        for item in (
            numerator_values,
            numerator_variances,
            denominator_values,
            denominator_variances,
        )
    ]
    if len({item.shape for item in arrays}) != 1:
        raise ValueError("All ratio arrays must have matching bins.")
    numerator, numerator_var, denominator, denominator_var = arrays
    valid = denominator != 0
    values = np.zeros_like(numerator)
    variances = np.zeros_like(numerator)
    values[valid] = numerator[valid] / denominator[valid]
    # Store sigma_R^2, not sigma_R. Boost Histogram's Weight storage expects
    # the variance, and plotting code obtains the error with sqrt(variance).
    variances[valid] = (
        numerator_var[valid] / np.square(denominator[valid])
        + np.square(numerator[valid])
        * denominator_var[valid]
        / np.power(denominator[valid], 4)
    )
    return values, variances


def _validate_pdf_member_values(member_values):
    """Validate an array whose first axis enumerates PDF members.

    Args:
        member_values (np.ndarray): Proposed PDF member values.

    Returns:
        np.ndarray: Floating-point member values.

    Raises:
        ValueError: If the array has no member axis or central member.
    """

    values = np.asarray(member_values, dtype=float)
    if values.ndim < 1 or values.shape[0] < 1:
        raise ValueError("PDF member values require a nonempty member axis.")
    return values


def _ordered_pdf_member_keys(hist_dict, central_key):
    """Validate and numerically order noncentral PDF-member keys.

    Args:
        hist_dict (dict[str, bh.Histogram]): Histograms keyed by PDF member.
        central_key (str): Key for the central PDF member.

    Returns:
        list[str]: Noncentral keys sorted by their integer member number.

    Raises:
        KeyError: If ``central_key`` is absent.
        ValueError: If keys do not follow ``PDFMemberN`` or
        ``PDFMemberNWeight`` naming, or if member numbers are duplicated.
    """

    if central_key not in hist_dict:
        raise KeyError(f"Central PDF member '{central_key}' was not found.")

    numbered_keys = []
    member_numbers = set()
    for key in hist_dict:
        if key == central_key:
            continue
        prefix = "PDFMember"
        if not key.startswith(prefix):
            raise ValueError(f"Unrecognized PDF member key: {key}")
        member_text = key[len(prefix):]
        if member_text.endswith("Weight"):
            member_text = member_text[:-len("Weight")]
        if not member_text.isdigit():
            raise ValueError(f"Unrecognized PDF member key: {key}")
        member_number = int(member_text)
        if member_number == 0 or member_number in member_numbers:
            raise ValueError(f"Duplicate or invalid PDF member number: {key}")
        member_numbers.add(member_number)
        numbered_keys.append((member_number, key))

    numbered_keys.sort()
    return [key for _, key in numbered_keys]


def _pdf_band_histograms(central_hist, lower_values, upper_values):
    """Copy a central histogram and replace values with PDF band limits.

    Args:
        central_hist (bh.Histogram): Central PDF-member histogram.
        lower_values (np.ndarray): Lower confidence limit, including flow bins.
        upper_values (np.ndarray): Upper confidence limit, including flow bins.

    Returns:
        tuple[bh.Histogram, bh.Histogram, bh.Histogram]: Independent central,
        lower, and upper histograms with central statistical variances.
    """

    central_copy = central_hist.copy()
    lower_hist = central_hist.copy()
    upper_hist = central_hist.copy()
    lower_hist.view(flow=True).value[...] = lower_values
    upper_hist.view(flow=True).value[...] = upper_values
    return central_copy, lower_hist, upper_hist

def calc_pdf_rms(hist_dict):
    rms_arr = np.shape(
        hist_dict["PDFMember0Weight"].view().variance
    )
    num_members = len(hist_dict.keys()) - 1
    for key in hist_dict:
        rms_arr += (
            hist_dict["PDFMember0Weight"].view().value
            - hist_dict[key].view().value
        )**2
    rms_arr = np.abs(
        np.sqrt(rms_arr/num_members)
    )
    hist_dict["PDFMember0Weight"].view().variance = rms_arr
    return(hist_dict)

def calc_pdf_mean(hist_dict, suffix):
    # Create mean NLO PDF histogram from individual families
    nnpdf31nlo_view = hist_dict["nnpdf31nlo" + suffix].view()
    ct18nlo_view = hist_dict["ct18nlo" + suffix].view()
    msht20nlo_view = hist_dict["msht20nlo" + suffix].view()
    nlo_mean_hist = hist_dict["nnpdf31nlo" + suffix].copy()
    nlo_mean_view = nlo_mean_hist.view()

    # Per-bin mean of the three NLO histograms
    values_stack = np.stack(
        [
            nnpdf31nlo_view.value,
            ct18nlo_view.value,
            msht20nlo_view.value,
        ],
        axis=0,
    )
    mean_values = np.mean(values_stack, axis=0)
    nlo_mean_view.value = mean_values
    nlo_mean_view.variance = (
        nnpdf31nlo_view.variance
        + ct18nlo_view.variance
        + msht20nlo_view.variance
    ) / 9.0
    hist_dict["nlo_mean" + suffix] = nlo_mean_hist
    return(hist_dict)

def calc_pdf_ratio_hists(central_hist, lower_hist, upper_hist):
    """Divide PDF confidence limits by their central histogram.

    Empty central bins remain zero. PDF bands are treated as derived values,
    so only their existing statistical variances are passed through.

    Args:
        central_hist (bh.Histogram): Central PDF-member histogram.
        lower_hist (bh.Histogram): Lower PDF confidence-limit histogram.
        upper_hist (bh.Histogram): Upper PDF confidence-limit histogram.

    Returns:
        tuple[bh.Histogram, bh.Histogram, bh.Histogram]: Lower, central, and
        upper ratios to the central histogram.
    """

    def divide_with_flow(numerator):
        if numerator.view(flow=True).value.shape != central_hist.view(
            flow=True
        ).value.shape:
            raise ValueError("PDF ratio histograms must have matching bins.")
        for numerator_axis, central_axis in zip(
            numerator.axes,
            central_hist.axes,
        ):
            if not np.array_equal(numerator_axis.edges, central_axis.edges):
                raise ValueError("PDF ratio histograms must have matching axes.")

        ratio = numerator.copy()
        numerator_view = numerator.view(flow=True)
        central_view = central_hist.view(flow=True)
        ratio_view = ratio.view(flow=True)
        valid = central_view.value != 0
        ratio_view.value[...] = 0.0
        ratio_view.variance[...] = 0.0
        np.divide(
            numerator_view.value,
            central_view.value,
            out=ratio_view.value,
            where=valid,
        )
        np.divide(
            numerator_view.variance,
            np.square(central_view.value),
            out=ratio_view.variance,
            where=valid,
        )
        return ratio

    centralratio_hist = divide_with_flow(central_hist)
    lowerratio_hist = divide_with_flow(lower_hist)
    upperratio_hist = divide_with_flow(upper_hist)
    return lowerratio_hist, centralratio_hist, upperratio_hist


def calc_rms_ratio_hists(central_hist, lowerRMS_hist, upperRMS_hist):
    """Provide the legacy name for PDF confidence-limit ratio histograms.

    Args:
        central_hist (bh.Histogram): Central PDF-member histogram.
        lowerRMS_hist (bh.Histogram): Lower PDF limit histogram.
        upperRMS_hist (bh.Histogram): Upper PDF limit histogram.

    Returns:
        tuple[bh.Histogram, bh.Histogram, bh.Histogram]: Lower, central, and
        upper ratios to the central histogram.
    """

    return calc_pdf_ratio_hists(central_hist, lowerRMS_hist, upperRMS_hist)

def fill_array(array, event, index):
    ''' Fills a numpy array with particle information from a pythia event.

    Fills a given numpy array with information about a specific particle
    from a pythia event..

    Args:
    array (np.array): Numpy array to be filled.  Should have 12 elements.
    event (pythia.event): Pythia event log.
    index (int): Index of the specific particle to be looked at within the
        pythia event.

    Returns:
    array (np.array): Filled Numpy array with information from the specific
                        particle.
    '''

    particle = event[index]
    px = particle.px()
    py = particle.py()
    pz = particle.pz()
    p = np.sqrt(px*px + py*py + pz*pz)
    array[:] = (px, py, pz,
                particle.pT(), p, particle.eta(), particle.e(),
                particle.phi(), particle.m0(), particle.id(),
                particle.charge(), particle.status())
    return(array)

def fill_array_big(array, event, index):
    ''' Fills a numpy array with particle information from a pythia event.

    Fills a given numpy array with information about a specific particle
    from a pythia event..

    Args:
    array (np.array): Numpy array to be filled.  Should have 12 elements.
    event (pythia.event): Pythia event log.
    index (int): Index of the specific particle to be looked at within the
        pythia event.

    Returns:
    array (np.array): Filled Numpy array with information from the specific
                        particle.
    '''

    particle = event[index]
    px = particle.px()
    py = particle.py()
    pz = particle.pz()
    p = np.sqrt(px*px + py*py + pz*pz)
    array[:] = (px, py, pz,
                particle.pT(), p, particle.eta(), particle.e(),
                particle.phi(), particle.m0(), particle.id(),
                particle.charge(), particle.status(),
                particle.hasVertex(),
                particle.xProd(), particle.yProd(), particle.zProd(),
                particle.tProd())
    return(array)

def is_final_particle(particle):
    '''Checks if a pythia particle is final-state compatible.

    Uses the Pythia isFinal() helper when available, and falls back to
    positive status codes for older bindings or particle-like objects.
    '''

    if hasattr(particle, "isFinal"):
        return(particle.isFinal())
    return(particle.status() > 0)

def final_same_pid_descendants(event, index, pid):
    '''Finds final descendants with the same signed PID.

    Args:
    event (pythia.event): Pythia event log.
    index (int): Starting particle index.
    pid (int): Signed PDG ID required for descendants.

    Returns:
    list[int]: Final-state-compatible descendant indices with the same PID.
    '''

    candidates = []
    for idaughter in event[index].daughterList():
        daughter = event[idaughter]
        if daughter.id() == pid and is_final_particle(daughter):
            candidates.append(idaughter)
        candidates.extend(final_same_pid_descendants(event, idaughter, pid))
    return(candidates)

def get_nonradiative_decay(event, particle_or_index):
    '''Gets the final same-PID copy in a non-radiative decay chain.

    Follows same signed-PDG-ID daughters through a Pythia event history. If the
    direct same-PID chain ends before a final-state-compatible particle, the
    remaining descendants are searched for one unambiguous final same-PID copy.

    Args:
    event (pythia.event): Pythia event log.
    particle_or_index (pythia.particle or int): Particle or index to trace.

    Returns:
    int or None: Bare-particle index, or None if the history is ambiguous.
    '''

    if isinstance(particle_or_index, int):
        index = particle_or_index
    else:
        index = particle_or_index.index()

    particle = event[index]
    same_pid_daughters = [
        idaughter for idaughter in particle.daughterList()
        if event[idaughter].id() == particle.id()
    ]

    if len(same_pid_daughters) == 1:
        return(get_nonradiative_decay(event, same_pid_daughters[0]))
    if len(same_pid_daughters) > 1:
        return(None)
    if is_final_particle(particle):
        return(index)

    final_candidates = final_same_pid_descendants(event, index, particle.id())
    unique_candidates = sorted(set(final_candidates))
    if len(unique_candidates) == 1:
        return(unique_candidates[0])
    return(None)

def get_target_children(target_index, event, child_index_list=[]):
    ''' Gets index of non-radiative target children in a pythia event.

    Finds the indicies of the children of a given target particle within a
    given pythia event.  Children that are radiative decays
    (target -> target + photon) are ignored.

    Args:
    target_index (int): Index of target particle in a pythia event.
    event (pythia.event): Pythia event log.
    child_index_list (list[int]): List of indices of the daughters of the
        target particle.  This list is given as a optional argument for use
        in recursive function calls and should generally not be needed by
        the user.

    Returns:
    child_index_list (list[int]): As described above.
    '''

    target = event[target_index]
    for idaughter in target.daughterList():
        child_index_list.append(idaughter)
        if abs(event[idaughter].id()) == abs(target.id()):
            child_index_list = get_target_children(idaughter, event,
                                                child_index_list)
    return(child_index_list)

def check_mother_pid(event, particle, pid):
    ''' Checks if a particles mother has a given pid.

    Checks if a particle's mother has a given pid.  Radiative decays
    (target -> target + photon) are ignored.

    Args:
    event (pythia.event): Pythia event log.
    particle (pythia.particle): Pythia particle to be investigated.
    pid (int): PID the mother of particles needs to be chcked against.

    Returns:
    bool: True if particle's mother has the given pid.  False if not.
    '''

    imother = particle.mother1()
    mother = event[imother]
    if mother.id() == pid:
        return(True)
    elif mother.id() == particle.id():
        return(check_mother_pid(event, mother, pid))
    else:
        return(False)

def check_radiative_decay(event, particle):
    ''' Checks if a particle decays radiatively.
    '''

    idaughter1 = particle.daughter1()
    idaughter2 = particle.daughter2()
    if idaughter1 == 0:
        return(False)
    elif idaughter2 == 0:
        if event[idaughter1] == particle.id():
            return(True)
        else:
            return(False)
    else:
        for index in range(idaughter2 - idaughter1):
            if event[idaughter1 + index] == particle.id():
                return(True)
        return(False)


def inspect_lo_pdf_schema(file_names, required_particle_branches):
    """Validate LO particle and PDF member schemas across input ROOT files.

    Args:
        file_names: Input ROOT paths.
        required_particle_branches: Required Born/Bare top-level branches.

    Returns:
        Numerically ordered member names keyed by PDF family.

    Raises:
        KeyError: A required tree or branch is missing.
        ValueError: Input files disagree on their member schemas.
    """

    required_particles = set(required_particle_branches)
    expected_members = None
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
            if CT09MCS_LO_BRANCH not in branches:
                raise KeyError(
                    f"Missing LO reference branch '{CT09MCS_LO_BRANCH}' "
                    f"in {file_name}."
                )
            file_members = {}
            for family, settings in LO_PDF_FAMILIES.items():
                branch = settings["branch"]
                if branch not in branches:
                    raise KeyError(f"Missing PDF branch '{branch}' in {file_name}")
                fields = tree.arrays([branch], entry_stop=1)[branch].fields
                members = sorted(fields, key=pdf_member_number)
                expected_names = [
                    f"PDFMember{index}"
                    for index in range(settings["members"])
                ]
                if members != expected_names:
                    raise ValueError(
                        f"PDF branch '{branch}' in {file_name} must contain "
                        f"exactly PDFMember0--PDFMember"
                        f"{settings['members'] - 1}; found {len(members)} "
                        "members."
                    )
                file_members[family] = members
            for family, settings in LO_CENTRAL_ONLY_PDFS.items():
                branch = settings["branch"]
                if branch not in branches:
                    raise KeyError(f"Missing PDF branch '{branch}' in {file_name}")
                fields = tree.arrays([branch], entry_stop=1)[branch].fields
                if fields:
                    raise ValueError(
                        f"Central-only PDF branch '{branch}' in {file_name} "
                        f"must be scalar; found fields {fields}."
                    )
                file_members[family] = [None]
            if expected_members is None:
                expected_members = file_members
            elif file_members != expected_members:
                raise ValueError(
                    f"PDF member fields in {file_name} do not match the first "
                    "input file."
                )
    return expected_members


def inspect_lo_scale_schema(file_names, required_particle_branches):
    """Validate the LO seven-point scale and central-PDF schema.

    Args:
        file_names: Input ROOT paths.
        required_particle_branches: Required Born/Bare top-level branches.

    Returns:
        Ordered scale source definitions and central row index.

    Raises:
        KeyError: A required branch is absent.
        ValueError: Scale schemas differ across input files.
    """

    required_particles = set(required_particle_branches)
    required_scale_fields = {
        field for _, field in LO_SCALE_SOURCES if field is not None
    }
    expected_fields = None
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
            for branch in (
                CT09MCS_LO_BRANCH,
                LO_SCALE_BRANCH,
                LO_PDF_FAMILIES["PDF4LHC21"]["branch"],
            ):
                if branch not in branches:
                    raise KeyError(f"Missing branch '{branch}' in {file_name}")
            scale_fields = set(
                tree.arrays([LO_SCALE_BRANCH], entry_stop=1)[
                    LO_SCALE_BRANCH
                ].fields
            )
            missing_scale_fields = required_scale_fields - scale_fields
            if missing_scale_fields:
                raise KeyError(
                    f"Missing seven-point scale fields in {file_name}: "
                    f"{sorted(missing_scale_fields)}"
                )
            pdf_fields = tree.arrays(
                [LO_PDF_FAMILIES["PDF4LHC21"]["branch"]],
                entry_stop=1,
            )[LO_PDF_FAMILIES["PDF4LHC21"]["branch"]].fields
            if "PDFMember0" not in pdf_fields:
                raise ValueError("PDF4LHC21_mc has no PDFMember0 central value.")
            selected_fields = tuple(
                field for _, field in LO_SCALE_SOURCES if field is not None
            )
            if expected_fields is None:
                expected_fields = selected_fields
            elif selected_fields != expected_fields:
                raise ValueError(
                    f"Scale fields in {file_name} do not match the first input."
                )
    return LO_SCALE_SOURCES, 0


def initialize_lo_general_histograms():
    """Create common LO general and Born/Bare comparison histograms.

    Returns:
        Dictionary of empty weighted histograms.
    """

    return {
        "rough": make_weight_histogram(bh.axis.Regular(8, 0, 200)),
        "fine": make_weight_histogram(bh.axis.Regular(50, 20, 306)),
        "nominal": make_weight_histogram(bh.axis.Variable(LO_VARIATION_BINS)),
        "born_selected": make_weight_histogram(bh.axis.Regular(50, 20, 306)),
        "bare_selected": make_weight_histogram(bh.axis.Regular(50, 20, 306)),
    }


def initialize_lo_pdf_histograms(pdf_members):
    """Create compact LO PDF accumulators and reference histograms.

    Args:
        pdf_members: Ordered member names by family.

    Returns:
        General histograms, member accumulators, and NominalWeight histogram.
    """

    general = initialize_lo_general_histograms()
    accumulators = initialize_pdf_member_accumulators(
        pdf_members,
        LO_VARIATION_BINS,
    )
    nominal_weight = make_weight_histogram(
        bh.axis.Variable(LO_VARIATION_BINS)
    )
    return general, accumulators, nominal_weight


def calculate_lo_pdf_results(accumulators, general_histogram, nominal_weight):
    """Normalize LO PDF members and calculate family confidence bands.

    Args:
        accumulators: Filled compact PDF accumulators.
        general_histogram: Constant-weight selected spectrum.
        nominal_weight: Raw NominalWeight spectrum.

    Returns:
        Family results, normalized CT09MCS spectrum, and PDF4LHC21 interval.
    """

    general_view = general_histogram.view(flow=True)
    nominal_view = nominal_weight.view(flow=True)
    normalization = calc_pdf_histogram_normalization_factor(
        nominal_weight,
        general_histogram,
    )
    results = {}
    pdf4lhc21_interval = None
    axis = bh.axis.Variable(LO_VARIATION_BINS)
    for family, settings in LO_PDF_FAMILIES.items():
        accumulator = accumulators[family]
        member_values = accumulator["sumw"]
        method = settings["method"]
        if method == "ordered":
            raw_band = calc_pdf_mc_envelope_values(member_values)
        elif method == "replica_stddev":
            raw_band = calc_pdf_mc_stddev_values(member_values)
        elif method == "asymmetric_hessian":
            raw_band = calc_pdf_asymmetric_hessian_values(
                member_values,
                confidence_scale=settings["confidence_scale"],
            )
        else:
            raise ValueError(f"Unsupported PDF uncertainty method for {family}.")
        normalized_band = normalize_pdf_band_values(
            raw_band[0],
            raw_band[1],
            raw_band[2],
            normalization,
        )
        band = tuple(
            histogram_from_flow_values(axis, values)
            for values in normalized_band
        )
        statistical_values, statistical_variances = (
            calc_uncorrelated_pdf_normalization(
                member_values[0],
                accumulator["central_sumw2"],
                nominal_view.value,
                nominal_view.variance,
                general_view.value,
                general_view.variance,
            )
        )
        results[family] = {
            "band": band,
            "ratio": calc_pdf_ratio_hists(*band),
            "central_member_raw": histogram_from_flow_values(
                axis,
                member_values[0],
                accumulator["central_sumw2"],
            ),
            "central_member_profile": profile_to_weight_histogram(
                accumulator["central_profile"]
            ),
            "statistical": histogram_from_flow_values(
                axis,
                statistical_values,
                statistical_variances,
            ),
        }
        if family == "PDF4LHC21":
            reweight_values, reweight_variances = calc_uncorrelated_ratio_values(
                member_values[0],
                accumulator["central_sumw2"],
                nominal_view.value,
                nominal_view.variance,
            )
            results[family]["ct09_reweight"] = histogram_from_flow_values(
                axis,
                reweight_values,
                reweight_variances,
            )
            pdf4lhc21_interval = calc_pdf_mc_cross_section_interval_values(
                member_values * normalization
            )
    for family, settings in LO_CENTRAL_ONLY_PDFS.items():
        accumulator = accumulators[family]
        if accumulator["members"] != [None]:
            raise ValueError(f"{family} must contain one scalar central value.")
        central_values = accumulator["sumw"][0] * normalization
        results[family] = {
            "central": histogram_from_flow_values(axis, central_values),
            "central_member_raw": histogram_from_flow_values(
                axis,
                accumulator["sumw"][0],
                accumulator["central_sumw2"],
            ),
            "central_member_profile": profile_to_weight_histogram(
                accumulator["central_profile"]
            ),
        }
    return results, general_histogram.copy(), pdf4lhc21_interval


def initialize_lo_scale_histograms():
    """Create common LO general, scale, PDF, and reference histograms.

    Returns:
        General histograms, scale histograms, PDF4LHC21, and NominalWeight.
    """

    general = initialize_lo_general_histograms()
    scale_histograms = {
        point: make_weight_histogram(bh.axis.Variable(LO_VARIATION_BINS))
        for point, _ in LO_SCALE_SOURCES
    }
    pdf4lhc21 = make_weight_histogram(bh.axis.Variable(LO_VARIATION_BINS))
    nominal_weight = make_weight_histogram(bh.axis.Variable(LO_VARIATION_BINS))
    return general, scale_histograms, pdf4lhc21, nominal_weight


def calculate_lo_scale_results(
    general_histogram,
    scale_histograms,
    pdf4lhc21_histogram,
    nominal_weight_histogram,
):
    """Normalize LO scale points and calculate binwise/coherent envelopes.

    Args:
        general_histogram: Constant-weight selected spectrum.
        scale_histograms: Raw seven-point histograms.
        pdf4lhc21_histogram: Raw central PDF4LHC21 histogram.
        nominal_weight_histogram: Raw NominalWeight reference histogram.

    Returns:
        Result histograms and coherent inclusive scale interval.
    """

    ordered_histograms = [
        scale_histograms[point] for point, _ in LO_SCALE_SOURCES
    ]
    validate_matching_histogram_axes(
        general_histogram,
        pdf4lhc21_histogram,
        nominal_weight_histogram,
        *ordered_histograms,
    )
    general_view = general_histogram.view(flow=True)
    pdf_view = pdf4lhc21_histogram.view(flow=True)
    nominal_view = nominal_weight_histogram.view(flow=True)
    pdf_factor = calc_pdf_normalization_factor(
        nominal_view.value,
        general_view.value,
    )
    central_values = pdf_view.value * pdf_factor
    statistical_values, statistical_variances = (
        calc_uncorrelated_pdf_normalization(
            pdf_view.value,
            pdf_view.variance,
            nominal_view.value,
            nominal_view.variance,
            general_view.value,
            general_view.variance,
        )
    )
    scale_values = np.stack(
        [histogram.view(flow=True).value for histogram in ordered_histograms]
    )
    normalized_members = calc_ratio_normalized_variations(
        scale_values,
        scale_values[0],
        central_values,
    )
    lower_values, upper_values = calc_variation_envelope_values(
        normalized_members
    )
    coherent_interval = calc_coherent_variation_interval_values(
        normalized_members,
        0,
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


def plot_lo_general_histogram(histogram, output_path):
    """Plot one selected Bare dilepton-mass histogram.

    Args:
        histogram: Histogram to draw.
        output_path: Destination image path.
    """

    fig, axis = plt.subplots()
    values = histogram.view().value
    axis.stairs(values, histogram.axes[0].edges, color="black")
    axis.errorbar(
        histogram.axes[0].centers,
        values,
        yerr=np.sqrt(histogram.view().variance),
        color="black",
        linestyle="",
        marker=".",
    )
    axis.set_xlim(histogram.axes[0].edges[0], DILEPTON_MASS_PLOT_MAX)
    axis.set_xlabel(r"$m(e\mu)$ [GeV]")
    axis.set_ylabel(r"$\sigma$ [fb]")
    fig.savefig(output_path)
    plt.close(fig)


def plot_lo_born_bare_comparison(born_histogram, bare_histogram, output_path):
    """Plot Bare-selected Born and Bare dilepton masses.

    Args:
        born_histogram: Born masses filled with the Bare-derived mask.
        bare_histogram: Bare masses filled with the same mask.
        output_path: Destination image path.
    """

    fig, axis = plt.subplots()
    axis.stairs(
        born_histogram.view().value,
        born_histogram.axes[0].edges,
        label="Born leptons (Bare-selected)",
        color="black",
    )
    axis.stairs(
        bare_histogram.view().value,
        bare_histogram.axes[0].edges,
        label="Bare leptons (Bare-selected)",
        color="teal",
    )
    axis.set_xlim(
        born_histogram.axes[0].edges[0],
        DILEPTON_MASS_PLOT_MAX,
    )
    axis.set_xlabel(r"$m(e\mu)$ [GeV]")
    axis.set_ylabel(r"$\sigma$ [fb]")
    axis.legend()
    fig.savefig(output_path)
    plt.close(fig)


def plot_lo_pdf_central_comparison(results, ct09_histogram, output_path):
    """Plot normalized central spectra for all requested LO PDF families.

    Args:
        results: Calculated family-level PDF results.
        ct09_histogram: Normalized CT09MCS reference spectrum.
        output_path: Destination image path.
    """

    fig, axis = plt.subplots()
    pdf4lhc21 = results["PDF4LHC21"]["band"]
    pdf4lhc21_settings = LO_PDF_FAMILIES["PDF4LHC21"]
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
    )
    for family, settings in LO_PDF_FAMILIES.items():
        central = results[family]["band"][0]
        axis.stairs(
            central.view().value,
            central.axes[0].edges,
            label=settings["label"],
            color=settings["color"],
        )
    for family, settings in LO_CENTRAL_ONLY_PDFS.items():
        central = results[family]["central"]
        axis.stairs(
            central.view().value,
            central.axes[0].edges,
            label=settings["label"],
            color=settings["color"],
        )
    axis.set_xlim(0, DILEPTON_MASS_PLOT_MAX)
    axis.set_xlabel(r"$m(e\mu)$ [GeV]")
    axis.set_ylabel(r"$\sigma$ [fb]")
    axis.legend(fontsize=14)
    fig.savefig(output_path)
    plt.close(fig)


def plot_pdf_central_member(
    histogram,
    label,
    color,
    output_path,
    nominal_bins,
):
    """Plot one unnormalized PDF central-member weighted spectrum.

    This diagnostic displays the member-0 sum of weights and its direct
    ``sum(w**2)`` statistical uncertainty before applying the binwise
    CT09MCS normalization used for the physical PDF predictions.

    Args:
        histogram: Raw member-0 weighted histogram.
        label: Human-readable PDF label.
        color: Matplotlib color for the PDF.
        output_path: Destination image path.
        nominal_bins: Dilepton-mass edges used for marker placement.
    """

    fig, axis = plt.subplots()
    values = histogram.view().value
    axis.stairs(
        values,
        histogram.axes[0].edges,
        color=color,
        label=f"{label} central member",
    )
    axis.errorbar(
        statistical_marker_centers(
            histogram,
            nominal_bins=nominal_bins,
        ),
        values,
        yerr=np.sqrt(histogram.view().variance),
        color="black",
        linestyle="",
        marker=".",
        label=r"Direct $\sqrt{\sum w^2}$ statistical",
    )
    axis.set_xlim(0, DILEPTON_MASS_PLOT_MAX)
    axis.set_xlabel(r"$m(e\mu)$ [GeV]")
    axis.set_ylabel("Raw central-member weighted yield")
    axis.legend(fontsize=14)
    fig.savefig(output_path)
    plt.close(fig)


def plot_lo_pdf_central_member(family, histogram, output_path):
    """Plot one LO unnormalized PDF central-member weighted spectrum."""

    settings = LO_PDF_FAMILIES.get(family)
    if settings is None:
        settings = LO_CENTRAL_ONLY_PDFS.get(family)
    if settings is None:
        raise ValueError(f"Unknown LO PDF family {family}.")
    plot_pdf_central_member(
        histogram,
        settings["label"],
        settings["color"],
        output_path,
        LO_VARIATION_BINS,
    )


def plot_pdf_central_member_profile(
    profile,
    label,
    color,
    output_path,
    nominal_bins,
):
    """Plot the mean and standard deviation of central PDF weights by mass.

    Args:
        profile: Boost Weight histogram containing the mean and spread.
        label: Human-readable PDF label.
        color: Matplotlib color for the PDF.
        output_path: Destination image path.
        nominal_bins: Dilepton-mass edges used for marker placement.
    """

    values = profile.view().value
    standard_deviation = np.sqrt(profile.view().variance)
    fig, axis = plt.subplots()
    axis.stairs(
        values,
        profile.axes[0].edges,
        color=color,
        label=f"{label} central-member mean",
    )
    axis.errorbar(
        statistical_marker_centers(
            profile,
            nominal_bins=nominal_bins,
        ),
        values,
        yerr=standard_deviation,
        color="black",
        linestyle="",
        marker=".",
        label="Weight standard deviation",
    )
    axis.set_xlim(0, DILEPTON_MASS_PLOT_MAX)
    axis.set_xlabel(r"$m(e\mu)$ [GeV]")
    axis.set_ylabel("Average central-member PDF weight")
    axis.legend(fontsize=14)
    fig.savefig(output_path)
    plt.close(fig)


def plot_lo_pdf_central_member_profile(family, profile, output_path):
    """Plot one LO profile of central-member PDF weights."""

    settings = LO_PDF_FAMILIES.get(family)
    if settings is None:
        settings = LO_CENTRAL_ONLY_PDFS.get(family)
    if settings is None:
        raise ValueError(f"Unknown LO PDF family {family}.")
    plot_pdf_central_member_profile(
        profile,
        settings["label"],
        settings["color"],
        output_path,
        LO_VARIATION_BINS,
    )


def plot_lo_pdf_family(family, results, output_folder):
    """Plot one LO PDF family spectrum and central-normalized ratio.

    Args:
        family: PDF family key.
        results: Calculated family-level PDF results.
        output_folder: Destination figure directory.
    """

    settings = LO_PDF_FAMILIES[family]
    central, lower, upper = results[family]["band"]
    statistical = results[family]["statistical"]
    edges = central.axes[0].edges
    fig, axis = plt.subplots()
    axis.stairs(
        central.view().value,
        edges,
        label=settings["label"],
        color=settings["color"],
    )
    axis.fill_between(
        edges,
        step_values(lower.view().value),
        step_values(upper.view().value),
        step="post",
        alpha=0.3,
        color=settings["color"],
        label=settings["method_label"],
    )
    axis.errorbar(
        statistical_marker_centers(
            statistical,
            nominal_bins=LO_VARIATION_BINS,
        ),
        statistical.view().value,
        yerr=np.sqrt(statistical.view().variance),
        color="black",
        linestyle="",
        marker=".",
        label="Statistical",
    )
    if family != "PDF4LHC21":
        reference_settings = LO_PDF_FAMILIES["PDF4LHC21"]
        reference_central, reference_lower, reference_upper = results[
            "PDF4LHC21"
        ]["band"]
        axis.stairs(
            reference_central.view().value,
            reference_central.axes[0].edges,
            color=reference_settings["color"],
            linestyle="--",
            linewidth=2,
            label="PDF4LHC21 central",
        )
        axis.fill_between(
            reference_central.axes[0].edges,
            step_values(reference_lower.view().value),
            step_values(reference_upper.view().value),
            step="post",
            alpha=0.15,
            color=reference_settings["color"],
            label="PDF4LHC21 68% CL",
        )
    axis.set_xlim(0, DILEPTON_MASS_PLOT_MAX)
    axis.set_xlabel(r"$m(e\mu)$ [GeV]")
    axis.set_ylabel(r"$\sigma$ [fb]")
    axis.legend(fontsize=14)
    fig.savefig(
        os.path.join(output_folder, f"DiLeptonMassPDFVariations_{family}.png")
    )
    plt.close(fig)

    lower_ratio, central_ratio, upper_ratio = results[family]["ratio"]
    populated_bins = central.view().value != 0
    lower_values = np.where(
        populated_bins,
        lower_ratio.view().value,
        np.nan,
    )
    central_values = np.where(
        populated_bins,
        central_ratio.view().value,
        np.nan,
    )
    upper_values = np.where(
        populated_bins,
        upper_ratio.view().value,
        np.nan,
    )
    fig, axis = plt.subplots()
    axis.axhline(1.0, color="black", linewidth=1)
    axis.stairs(
        central_values,
        central_ratio.axes[0].edges,
        color=settings["color"],
    )
    axis.fill_between(
        central_ratio.axes[0].edges,
        step_values(lower_values),
        step_values(upper_values),
        step="post",
        alpha=0.3,
        color=settings["color"],
    )
    axis.set_xlim(0, DILEPTON_MASS_PLOT_MAX)
    axis.set_ylim(
        *centered_ratio_limits(
            lower_values,
            central_values,
            upper_values,
        )
    )
    axis.set_xlabel(r"$m(e\mu)$ [GeV]")
    axis.set_ylabel("PDF / central")
    fig.savefig(
        os.path.join(
            output_folder,
            f"DiLeptonMassPDFVariations_Ratio_{family}.png",
        )
    )
    plt.close(fig)


def plot_lo_pdf_reweight(histogram, output_path):
    """Plot the PDF4LHC21-over-CT09MCS reweight factor.

    Args:
        histogram: Reweight-factor histogram.
        output_path: Destination image path.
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
        color="purple",
        label="PDF4LHC21 / CT09MCS",
    )
    axis.errorbar(
        statistical_marker_centers(
            histogram,
            nominal_bins=LO_VARIATION_BINS,
        ),
        visible_values,
        yerr=standard_deviation,
        color="black",
        linestyle="",
        marker=".",
    )
    axis.set_xlim(0, DILEPTON_MASS_PLOT_MAX)
    axis.set_ylim(
        *centered_ratio_limits(
            visible_lower,
            visible_values,
            visible_upper,
        )
    )
    axis.set_xlabel(r"$m(e\mu)$ [GeV]")
    axis.set_ylabel("PDF reweight factor")
    axis.legend()
    fig.savefig(output_path)
    plt.close(fig)


def plot_lo_scale_variations(
    results,
    spectrum_output_path,
    ratio_output_path,
):
    """Plot the normalized LO scale spectrum and ratio separately.

    Args:
        results: Calculated scale result histograms.
        spectrum_output_path: Destination path for the cross-section plot.
        ratio_output_path: Destination path for the scale-ratio plot.
    """

    central = results["central"]
    lower = results["lower"]
    upper = results["upper"]
    statistical = results["statistical"]
    edges = central.axes[0].edges
    spectrum_figure, spectrum_axis = plt.subplots()
    spectrum_axis.stairs(
        central.view().value,
        edges,
        color="black",
        label="PDF4LHC21-scaled central",
    )
    spectrum_axis.fill_between(
        edges,
        step_values(lower.view().value),
        step_values(upper.view().value),
        step="post",
        alpha=0.3,
        color="tab:blue",
        label="Seven-point scale envelope",
    )
    spectrum_axis.errorbar(
        statistical_marker_centers(
            statistical,
            nominal_bins=LO_VARIATION_BINS,
        ),
        statistical.view().value,
        yerr=np.sqrt(statistical.view().variance),
        color="black",
        linestyle="",
        marker=".",
    )
    spectrum_axis.set_xlim(0, DILEPTON_MASS_PLOT_MAX)
    spectrum_axis.set_xlabel(r"$m(e\mu)$ [GeV]")
    spectrum_axis.set_ylabel(r"$\sigma$ [fb]")
    spectrum_axis.legend(fontsize=14)
    spectrum_figure.savefig(spectrum_output_path)
    plt.close(spectrum_figure)

    central_values = central.view().value
    lower_ratio = np.ones_like(central_values)
    upper_ratio = np.ones_like(central_values)
    np.divide(
        lower.view().value,
        central_values,
        out=lower_ratio,
        where=central_values != 0,
    )
    np.divide(
        upper.view().value,
        central_values,
        out=upper_ratio,
        where=central_values != 0,
    )
    ratio_figure, ratio_axis = plt.subplots()
    ratio_axis.axhline(1.0, color="black", linewidth=1)
    ratio_axis.fill_between(
        edges,
        step_values(lower_ratio),
        step_values(upper_ratio),
        step="post",
        alpha=0.3,
        color="tab:blue",
    )
    ratio_axis.set_ylim(0.8, 1.2)
    ratio_axis.set_xlim(0, DILEPTON_MASS_PLOT_MAX)
    ratio_axis.set_ylabel("Scale / central")
    ratio_axis.set_xlabel(r"$m(e\mu)$ [GeV]")
    ratio_figure.savefig(ratio_output_path)
    plt.close(ratio_figure)


def build_lo_pdf_output_histograms(
    general,
    results,
    nominal_weight_raw,
    ct09_central,
):
    """Build the WW-compatible public output mapping for an LO PDF run.

    Args:
        general: General selected-candidate histograms.
        results: Calculated PDF-family confidence bands.
        nominal_weight_raw: Raw ``NominalWeight`` spectrum.
        ct09_central: CT09MCS spectrum after binwise normalization.

    Returns:
        Public histogram names mapped to histograms.
    """

    output = {
        "DiLeptonMassRough": general["rough"],
        "DileptonMassFine": general["fine"],
        "DileptonKFactorFine": general["nominal"],
        "OS__NormalID_DiLeptonMassSystematics_": general["nominal"],
        "DiLeptonMassGeneralNominal": general["nominal"],
        "DiLeptonMass_BornSelected": general["born_selected"],
        "DiLeptonMass_BareSelected": general["bare_selected"],
        "DiLeptonMass_CT09MCS_RawWeight": nominal_weight_raw,
        "DiLeptonMass_CT09MCS_Central": ct09_central,
        "PDFReweight_PDF4LHC21OverCT09MCS": (
            results["PDF4LHC21"]["ct09_reweight"]
        ),
    }
    for family in LO_PDF_FAMILIES:
        central, lower, upper = results[family]["band"]
        lower_ratio, central_ratio, upper_ratio = results[family]["ratio"]
        output.update(
            {
                f"DiLeptonMass_{family}_Central": central,
                f"DiLeptonMass_{family}_Lower68CL": lower,
                f"DiLeptonMass_{family}_Upper68CL": upper,
                f"DiLeptonMass_{family}_Statistical": (
                    results[family]["statistical"]
                ),
                f"DiLeptonMass_{family}_CentralMemberRawWeight": (
                    results[family]["central_member_raw"]
                ),
                f"DiLeptonMass_{family}_CentralMemberWeightProfile": (
                    results[family]["central_member_profile"]
                ),
                f"PDFRatio_{family}_Central": central_ratio,
                f"PDFRatio_{family}_Lower68CL": lower_ratio,
                f"PDFRatio_{family}_Upper68CL": upper_ratio,
            }
        )
    for family in LO_CENTRAL_ONLY_PDFS:
        output[f"DiLeptonMass_{family}_Central"] = results[family]["central"]
        output[f"DiLeptonMass_{family}_CentralMemberRawWeight"] = results[
            family
        ]["central_member_raw"]
        output[f"DiLeptonMass_{family}_CentralMemberWeightProfile"] = results[
            family
        ]["central_member_profile"]
    return output


def build_lo_scale_output_histograms(general, results):
    """Build the WW-compatible public output mapping for an LO scale run.

    Args:
        general: General selected-candidate histograms.
        results: Calculated central prediction and scale envelope.

    Returns:
        Public histogram names mapped to histograms.
    """

    return {
        "DiLeptonMassGeneralRough": general["rough"],
        "DiLeptonMassGeneralFine": general["fine"],
        "DiLeptonMassGeneralNominal": general["nominal"],
        "DileptonKFactorFine": general["nominal"],
        "DiLeptonMass_BornSelected": general["born_selected"],
        "DiLeptonMass_BareSelected": general["bare_selected"],
        "DiLeptonMassScaleCentral": results["central"],
        "DiLeptonMassScaleLower": results["lower"],
        "DiLeptonMassScaleUpper": results["upper"],
        "DiLeptonMassScaleStatistical": results["statistical"],
    }


def save_histogram_outputs(output_name, histograms):
    """Write a public histogram mapping to ROOT and pickle files.

    Args:
        output_name: Base name for both output files.
        histograms: Public histogram mapping.

    Returns:
        ROOT and pickle output paths.
    """

    folder = os.path.join(find_WW_path(), "GenLevelStudies", "Histograms")
    os.makedirs(folder, exist_ok=True)
    root_path = os.path.join(folder, f"{output_name}.root")
    pickle_path = os.path.join(folder, f"{output_name}.pkl")
    with uproot.recreate(root_path) as root_file:
        for name, histogram in histograms.items():
            root_file[name] = histogram
    with open(pickle_path, "wb") as output_file:
        pickle.dump(
            {name: [histogram] for name, histogram in histograms.items()},
            output_file,
        )
    return root_path, pickle_path


def save_lo_outputs(output_name, histograms):
    """Provide the established LO name for shared histogram serialization."""

    return save_histogram_outputs(output_name, histograms)


def initialize_dilepton_histograms():
    """Create common Bare spectra, selected comparisons, and mass profile.

    Returns:
        Dictionary of weighted histograms plus a native mean mass profile.
    """

    return {
        "rough": make_weight_histogram(bh.axis.Regular(8, 0, 200)),
        "fine": make_weight_histogram(bh.axis.Regular(50, 20, 306)),
        "nominal": make_weight_histogram(bh.axis.Variable(VARIATION_BINS)),
        "born_selected": make_weight_histogram(bh.axis.Regular(50, 20, 306)),
        "bare_selected": make_weight_histogram(bh.axis.Regular(50, 20, 306)),
        "mass_profile": make_mean_profile(bh.axis.Variable(VARIATION_BINS)),
    }


def fill_selected_dilepton_histograms(
    general,
    born_mass,
    bare_mass,
    cross_section_weight,
):
    """Fill common spectra from an already selected dilepton sample.

    Args:
        general: Mapping returned by :func:`initialize_dilepton_histograms`.
        born_mass: Selected Born dilepton masses in GeV.
        bare_mass: Selected Bare dilepton masses in GeV.
        cross_section_weight: Constant per-candidate normalization.
    """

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
    general["mass_profile"].fill(bare_mass, sample=bare_mass)


def inspect_nlo_pdf_schema(
    file_names,
    families=NLO_PDF_FAMILIES,
    required_particle_branches=REQUIRED_DILEPTON_BRANCHES,
):
    """Validate modern NLO particle and PDF schemas across ROOT inputs.

    Args:
        file_names: Input ROOT paths.
        families: PDF-family configuration keyed by public family name.
        required_particle_branches: Required Born/Bare branch names.

    Returns:
        Numerically ordered member names by family and the CT09MCS branch.

    Raises:
        KeyError: A required tree or branch is missing.
        ValueError: Input files disagree on schemas or lack member zero.
    """

    expected_members = None
    expected_reference = None
    required_particles = set(required_particle_branches)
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
            reference_branch = resolve_ct09mcs_weight_branch(branches)
            file_members = {}
            for family, settings in families.items():
                branch = settings["branch"]
                if branch not in branches:
                    raise KeyError(f"Missing PDF branch '{branch}' in {file_name}")
                fields = tree.arrays([branch], entry_stop=1)[branch].fields
                members = sorted(fields, key=pdf_member_number)
                if not members or members[0] != "PDFMember0":
                    raise ValueError(
                        f"PDF branch '{branch}' has no PDFMember0 central value."
                    )
                file_members[family] = members
            if expected_members is None:
                expected_members = file_members
                expected_reference = reference_branch
            elif file_members != expected_members:
                raise ValueError(
                    f"PDF member fields in {file_name} do not match the first "
                    "input file."
                )
            elif reference_branch != expected_reference:
                raise ValueError(
                    f"CT09MCS branch in {file_name} does not match the first "
                    "input file."
                )
    return expected_members, expected_reference


def parse_lhe_scale_token(token):
    """Parse a scientific-notation token used in NLO scale field names.

    Args:
        token: Token such as ``0_50000E_00``.

    Returns:
        Floating-point scale multiplier.

    Raises:
        ValueError: The token is malformed.
    """

    match = re.match(r"^([+-]?\d+)_(\d+)E_([+-]?\d+)$", token)
    if match is None:
        raise ValueError(f"Unrecognized LHE scale token: {token}")
    integer, fraction, exponent = match.groups()
    return float(f"{integer}.{fraction}") * np.power(10.0, int(exponent))


def parse_nlo_scale_field(field_name):
    """Extract ``(muR, muF)`` from a modern NLO scale field name.

    Args:
        field_name: LHE scale-variation record field.

    Returns:
        Renormalization and factorization multipliers.

    Raises:
        ValueError: The field name is malformed.
    """

    match = re.match(r"^dyn_[^_]+_muR_(.+)_muF_(.+)$", field_name)
    if match is None:
        raise ValueError(f"Unrecognized scale-variation field: {field_name}")
    return (
        float(parse_lhe_scale_token(match.group(1))),
        float(parse_lhe_scale_token(match.group(2))),
    )


def inspect_nlo_scale_schema(
    file_names,
    required_particle_branches=REQUIRED_DILEPTON_BRANCHES,
):
    """Resolve the NLO seven-point scale fields across input ROOT files.

    Args:
        file_names: Input ROOT paths.
        required_particle_branches: Required Born/Bare branch names.

    Returns:
        Ordered scale fields, central row index, and CT09MCS branch name.

    Raises:
        KeyError: A required tree or branch is missing.
        ValueError: A scale point is missing, duplicated, or inconsistent.
    """

    expected_fields = None
    expected_reference = None
    required_particles = set(required_particle_branches)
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
            for branch in (NLO_SCALE_BRANCH, NLO_PDF4LHC21_BRANCH):
                if branch not in branches:
                    raise KeyError(f"Missing branch '{branch}' in {file_name}")
            reference_branch = resolve_ct09mcs_weight_branch(branches)
            scale_record = tree.arrays(
                [NLO_SCALE_BRANCH],
                entry_stop=1,
            )[NLO_SCALE_BRANCH]
            point_to_field = {}
            for field in scale_record.fields:
                point = parse_nlo_scale_field(field)
                if point in point_to_field:
                    raise ValueError(f"Duplicate scale point {point} in {file_name}.")
                point_to_field[point] = field
            missing_points = [
                point for point in NLO_SCALE_POINTS if point not in point_to_field
            ]
            if missing_points:
                raise ValueError(
                    f"Missing required seven-point scales in {file_name}: "
                    f"{missing_points}"
                )
            fields = [point_to_field[point] for point in NLO_SCALE_POINTS]
            pdf_fields = tree.arrays(
                [NLO_PDF4LHC21_BRANCH],
                entry_stop=1,
            )[NLO_PDF4LHC21_BRANCH].fields
            if NLO_PDF4LHC21_CENTRAL_MEMBER not in pdf_fields:
                raise ValueError(
                    f"{NLO_PDF4LHC21_BRANCH} has no "
                    f"{NLO_PDF4LHC21_CENTRAL_MEMBER}."
                )
            if expected_fields is None:
                expected_fields = fields
                expected_reference = reference_branch
            elif fields != expected_fields:
                raise ValueError(
                    f"Scale fields in {file_name} do not match the first input."
                )
            elif reference_branch != expected_reference:
                raise ValueError(
                    f"CT09MCS branch in {file_name} does not match the first input."
                )
    return expected_fields, 0, expected_reference


def initialize_nlo_pdf_histograms(pdf_members):
    """Create common NLO PDF histograms and compact member accumulators.

    Args:
        pdf_members: Ordered PDF member names by family.

    Returns:
        General histograms, member accumulators, and raw CT09MCS histogram.
    """

    general = initialize_dilepton_histograms()
    accumulators = initialize_pdf_member_accumulators(
        pdf_members,
        VARIATION_BINS,
    )
    reference = make_weight_histogram(bh.axis.Variable(VARIATION_BINS))
    return general, accumulators, reference


def calculate_nlo_pdf_results(
    accumulators,
    general_histogram,
    reference_histogram,
    families=NLO_PDF_FAMILIES,
):
    """Normalize NLO PDF members and calculate family uncertainty bands.

    Args:
        accumulators: Filled compact PDF member accumulators.
        general_histogram: Constant-weight selected Bare spectrum.
        reference_histogram: Raw CT09MCS weighted spectrum.
        families: PDF-family configuration.

    Returns:
        Family results, normalized CT09MCS histogram, and PDF4LHC21 interval.
    """

    general_view = general_histogram.view(flow=True)
    reference_view = reference_histogram.view(flow=True)
    normalization = calc_pdf_histogram_normalization_factor(
        reference_histogram,
        general_histogram,
    )
    axis = bh.axis.Variable(VARIATION_BINS)
    results = {}
    pdf4lhc21_interval = None
    for family, settings in families.items():
        accumulator = accumulators[family]
        member_values = accumulator["sumw"]
        method = settings["method"]
        if method == "ordered":
            raw_band = calc_pdf_mc_envelope_values(member_values)
        elif method == "replica_stddev":
            raw_band = calc_pdf_mc_stddev_values(member_values)
        elif method == "asymmetric_hessian":
            raw_band = calc_pdf_asymmetric_hessian_values(
                member_values,
                confidence_scale=settings["confidence_scale"],
            )
        else:
            raise ValueError(f"Unsupported PDF uncertainty method for {family}.")
        normalized_band = normalize_pdf_band_values(
            raw_band[0],
            raw_band[1],
            raw_band[2],
            normalization,
        )
        band = tuple(
            histogram_from_flow_values(axis, values)
            for values in normalized_band
        )
        statistical_values, statistical_variances = (
            calc_uncorrelated_pdf_normalization(
                member_values[0],
                accumulator["central_sumw2"],
                reference_view.value,
                reference_view.variance,
                general_view.value,
                general_view.variance,
            )
        )
        results[family] = {
            "band": band,
            "ratio": calc_pdf_ratio_hists(*band),
            "statistical": histogram_from_flow_values(
                axis,
                statistical_values,
                statistical_variances,
            ),
            "central_member_raw": histogram_from_flow_values(
                axis,
                member_values[0],
                accumulator["central_sumw2"],
            ),
            "central_member_profile": profile_to_weight_histogram(
                accumulator["central_profile"]
            ),
        }
        if family == "PDF4LHC21":
            reweight_values, reweight_variances = calc_uncorrelated_ratio_values(
                member_values[0],
                accumulator["central_sumw2"],
                reference_view.value,
                reference_view.variance,
            )
            results[family]["ct09_reweight"] = histogram_from_flow_values(
                axis,
                reweight_values,
                reweight_variances,
            )
            pdf4lhc21_interval = calc_pdf_mc_cross_section_interval_values(
                member_values * normalization
            )
    return results, general_histogram.copy(), pdf4lhc21_interval


def initialize_nlo_scale_histograms(scale_fields):
    """Create common NLO scale, PDF4LHC21, and reference histograms.

    Args:
        scale_fields: Ordered seven-point scale field names.

    Returns:
        General, scale, PDF4LHC21, and CT09MCS histogram collections.
    """

    general = initialize_dilepton_histograms()
    scales = {
        field: make_weight_histogram(bh.axis.Variable(VARIATION_BINS))
        for field in scale_fields
    }
    pdf4lhc21 = make_weight_histogram(bh.axis.Variable(VARIATION_BINS))
    reference = make_weight_histogram(bh.axis.Variable(VARIATION_BINS))
    return general, scales, pdf4lhc21, reference


def calculate_nlo_scale_results(
    general_histogram,
    scale_histograms,
    scale_fields,
    central_index,
    pdf4lhc21_histogram,
    reference_histogram,
):
    """Normalize NLO scale members and calculate binwise/coherent envelopes.

    Args:
        general_histogram: Constant-weight selected Bare spectrum.
        scale_histograms: Raw scale histograms keyed by field.
        scale_fields: Ordered seven-point scale fields.
        central_index: Row containing the central scale.
        pdf4lhc21_histogram: Raw PDF4LHC21 member-zero histogram.
        reference_histogram: Raw CT09MCS histogram.

    Returns:
        Result histogram mapping and coherent integrated interval.
    """

    ordered_scales = [scale_histograms[field] for field in scale_fields]
    validate_matching_histogram_axes(
        general_histogram,
        pdf4lhc21_histogram,
        reference_histogram,
        *ordered_scales,
    )
    general_view = general_histogram.view(flow=True)
    pdf_view = pdf4lhc21_histogram.view(flow=True)
    reference_view = reference_histogram.view(flow=True)
    pdf_factor = calc_pdf_normalization_factor(
        reference_view.value,
        general_view.value,
    )
    central_values = pdf_view.value * pdf_factor
    statistical_values, statistical_variances = (
        calc_uncorrelated_pdf_normalization(
            pdf_view.value,
            pdf_view.variance,
            reference_view.value,
            reference_view.variance,
            general_view.value,
            general_view.variance,
        )
    )
    scale_values = np.stack(
        [histogram.view(flow=True).value for histogram in ordered_scales]
    )
    scale_variances = np.stack(
        [histogram.view(flow=True).variance for histogram in ordered_scales]
    )
    normalized_members = calc_ratio_normalized_variations(
        scale_values,
        scale_values[central_index],
        central_values,
    )
    normalized_member_variances = calc_ratio_normalized_variation_variances(
        scale_values,
        scale_variances,
        scale_values[central_index],
        scale_variances[central_index],
        central_values,
        statistical_variances,
        central_index,
    )
    lower_values, upper_values = calc_variation_envelope_values(
        normalized_members
    )
    lower_variances, upper_variances = calc_variation_envelope_variances(
        normalized_members,
        normalized_member_variances,
    )
    coherent_interval = calc_coherent_variation_interval_values(
        normalized_members,
        central_index,
    )
    axis = general_histogram.axes[0]
    results = {
        "central": histogram_from_flow_values(axis, central_values),
        "lower": histogram_from_flow_values(
            axis,
            lower_values,
            lower_variances,
        ),
        "upper": histogram_from_flow_values(
            axis,
            upper_values,
            upper_variances,
        ),
        "statistical": histogram_from_flow_values(
            axis,
            statistical_values,
            statistical_variances,
        ),
        "normalized_members": normalized_members,
        "normalized_member_variances": normalized_member_variances,
    }
    return results, coherent_interval


def build_ttbar_lo_output_histograms(general):
    """Build the public constant-weight ttbar LO histogram mapping.

    Args:
        general: Filled common dilepton histograms.

    Returns:
        Public histogram names mapped to Boost histograms.
    """

    mass_profile = profile_to_weight_histogram(general["mass_profile"])
    return {
        "DiLeptonMassGeneralRough": general["rough"],
        "DiLeptonMassGeneralFine": general["fine"],
        "DiLeptonMassGeneralNominal": general["nominal"],
        "DiLeptonMass_BornSelected": general["born_selected"],
        "DiLeptonMass_BareSelected": general["bare_selected"],
        "DileptonKFactorFine": general["nominal"],
        "DileptonKFactorProfile": mass_profile,
        "DiLeptonMassProfile": mass_profile,
    }


def build_nlo_pdf_output_histograms(
    general,
    results,
    reference_raw,
    reference_central,
):
    """Build modern and exact legacy-compatible NLO PDF output keys.

    Args:
        general: Filled common dilepton histograms.
        results: Calculated family-level PDF results.
        reference_raw: Raw CT09MCS histogram.
        reference_central: Normalized CT09MCS histogram.

    Returns:
        Public output histogram mapping without legacy MeanPDF placeholders.
    """

    mass_profile = profile_to_weight_histogram(general["mass_profile"])
    output = {
        "DiLeptonMassGeneralRough": general["rough"],
        "DiLeptonMassGeneralFine": general["fine"],
        "DiLeptonMassGeneralNominal": general["nominal"],
        "DiLeptonMass_BornSelected": general["born_selected"],
        "DiLeptonMass_BareSelected": general["bare_selected"],
        "DileptonKFactorFine": general["nominal"],
        "DileptonKFactorProfile": mass_profile,
        "DiLeptonMassProfile": mass_profile,
        "DiLeptonMass_CT09MCS_RawWeight": reference_raw,
        "DiLeptonMass_CT09MCS_Central": reference_central,
        "PDFReweight_PDF4LHC21OverCT09MCS": (
            results["PDF4LHC21"]["ct09_reweight"]
        ),
    }
    for family in NLO_PDF_FAMILIES:
        central, lower, upper = results[family]["band"]
        lower_ratio, central_ratio, upper_ratio = results[family]["ratio"]
        output.update(
            {
                f"DiLeptonMass_{family}_Central": central,
                f"DiLeptonMass_{family}_Lower68CL": lower,
                f"DiLeptonMass_{family}_Upper68CL": upper,
                f"DiLeptonMass_{family}_Statistical": (
                    results[family]["statistical"]
                ),
                f"DiLeptonMass_{family}_CentralMemberRawWeight": (
                    results[family]["central_member_raw"]
                ),
                f"DiLeptonMass_{family}_CentralMemberWeightProfile": (
                    results[family]["central_member_profile"]
                ),
                f"PDFRatio_{family}_Central": central_ratio,
                f"PDFRatio_{family}_Lower68CL": lower_ratio,
                f"PDFRatio_{family}_Upper68CL": upper_ratio,
                f"DileptonKFactorFine_{family}_Central": central,
                f"DileptonKFactorFine_{family}_LowerRMS": lower,
                f"DileptonKFactorFine_{family}_UpperRMS": upper,
            }
        )
    return output


def build_nlo_scale_output_histograms(general, results):
    """Build modern and exact legacy-compatible NLO scale output keys.

    Args:
        general: Filled common dilepton histograms.
        results: Calculated scale result histograms.

    Returns:
        Public output histogram mapping.
    """

    mass_profile = profile_to_weight_histogram(general["mass_profile"])
    return {
        "DiLeptonMassGeneralRough": general["rough"],
        "DiLeptonMassGeneralFine": general["fine"],
        "DiLeptonMassGeneralNominal": general["nominal"],
        "DiLeptonMass_BornSelected": general["born_selected"],
        "DiLeptonMass_BareSelected": general["bare_selected"],
        "DiLeptonMassScaleCentral": results["central"],
        "DiLeptonMassScaleLowerEnvelope": results["lower"],
        "DiLeptonMassScaleUpperEnvelope": results["upper"],
        "DiLeptonMassScaleStatistical": results["statistical"],
        "DileptonKFactorFine_mu10": results["central"],
        "DileptonKFactorFine_lowerenv": results["lower"],
        "DileptonKFactorFine_upperenv": results["upper"],
        "DileptonKFactorProfile": mass_profile,
        "DiLeptonMassProfile": mass_profile,
    }


def load_histogram_pickle(path):
    """Load and normalize the repository's histogram pickle format.

    Args:
        path: Pickle file containing ``name -> [histogram]`` or direct values.

    Returns:
        Mapping from public key to one Boost histogram.

    Raises:
        TypeError: The pickle does not contain a dictionary or a value is not
            a histogram.
    """

    with open(path, "rb") as input_file:
        payload = pickle.load(input_file)
    if not isinstance(payload, dict):
        raise TypeError(f"Histogram pickle must contain a dictionary: {path}")
    histograms = {}
    for key, value in payload.items():
        histogram = value[0] if isinstance(value, (list, tuple)) else value
        if not isinstance(histogram, bh.Histogram):
            raise TypeError(f"Histogram key '{key}' in {path} is not a histogram.")
        histograms[key] = histogram
    return histograms


def require_histogram(histograms, key, source_name="histogram file"):
    """Return one required histogram with a contextual missing-key error.

    Args:
        histograms: Histogram mapping.
        key: Required public histogram key.
        source_name: Human-readable input name for errors.

    Returns:
        Requested histogram.

    Raises:
        KeyError: The key is absent.
    """

    if key not in histograms:
        raise KeyError(f"Missing histogram '{key}' in {source_name}.")
    return histograms[key]


def plot_dilepton_histogram(histogram, output_path):
    """Plot one selected Bare dilepton spectrum with statistical errors.

    Args:
        histogram: Weighted dilepton-mass histogram.
        output_path: Destination image path.
    """

    values = histogram.view().value
    errors = np.sqrt(histogram.view().variance)
    fig, axis = plt.subplots()
    axis.stairs(values, histogram.axes[0].edges, color="black", linewidth=2)
    axis.errorbar(
        statistical_marker_centers(
            histogram,
            nominal_bins=VARIATION_BINS,
        ),
        values,
        yerr=errors,
        color="black",
        linestyle="",
        marker=".",
        label="Statistical uncertainty",
    )
    axis.set_xlim(histogram.axes[0].edges[0], DILEPTON_MASS_PLOT_MAX)
    axis.set_xlabel(r"$m(e\mu)$ [GeV]")
    axis.set_ylabel(r"$\sigma$ [fb]")
    axis.legend(fontsize=14)
    fig.tight_layout()
    fig.savefig(output_path)
    plt.close(fig)


def plot_selected_born_bare(born_histogram, bare_histogram, output_path):
    """Plot Bare-selected Born/Bare masses and their Bare-over-Born ratio.

    Args:
        born_histogram: Born masses filled with the Bare-derived mask.
        bare_histogram: Bare masses filled with the same mask.
        output_path: Destination image path.
    """

    validate_matching_histogram_axes(born_histogram, bare_histogram)
    born_values = born_histogram.view().value
    bare_values = bare_histogram.view().value
    ratio = np.full_like(bare_values, np.nan, dtype=float)
    np.divide(bare_values, born_values, out=ratio, where=born_values != 0)
    fig, (spectrum_axis, ratio_axis) = plt.subplots(
        2,
        1,
        sharex=True,
        constrained_layout=True,
        gridspec_kw={"height_ratios": [3, 1]},
    )
    edges = born_histogram.axes[0].edges
    spectrum_axis.stairs(
        born_values,
        edges,
        color="black",
        label="Born leptons (Bare-selected)",
    )
    spectrum_axis.stairs(
        bare_values,
        edges,
        color="teal",
        label="Bare leptons (Bare-selected)",
    )
    spectrum_axis.set_ylabel(r"$\sigma$ [fb]")
    spectrum_axis.legend(fontsize=14)
    ratio_axis.axhline(1.0, color="black", linewidth=1)
    ratio_axis.stairs(ratio, edges, color="teal")
    ratio_axis.set_xlabel(r"$m(e\mu)$ [GeV]")
    ratio_axis.set_ylabel("Bare / Born")
    ratio_axis.set_ylim(0.5, 1.5)
    spectrum_axis.set_xlim(20, DILEPTON_MASS_PLOT_MAX)
    fig.savefig(output_path)
    plt.close(fig)


def plot_nlo_pdf_central_comparison(results, reference, output_path):
    """Plot the CT09MCS reference and every NLO PDF central prediction.

    Args:
        results: Calculated NLO PDF family results.
        reference: Normalized CT09MCS histogram.
        output_path: Destination image path.
    """

    fig, axis = plt.subplots()
    primary = results["PDF4LHC21"]["band"]
    settings = NLO_PDF_FAMILIES["PDF4LHC21"]
    axis.fill_between(
        primary[0].axes[0].edges,
        step_values(primary[1].view().value),
        step_values(primary[2].view().value),
        step="post",
        color=settings["color"],
        alpha=0.2,
        label="PDF4LHC21 68% CL",
    )
    axis.stairs(
        reference.view().value,
        reference.axes[0].edges,
        color="black",
        label="CT09MCS",
    )
    for family, settings in NLO_PDF_FAMILIES.items():
        central = results[family]["band"][0]
        axis.stairs(
            central.view().value,
            central.axes[0].edges,
            color=settings["color"],
            label=settings["label"],
        )
    axis.set_xlim(0, DILEPTON_MASS_PLOT_MAX)
    axis.set_xlabel(r"$m(e\mu)$ [GeV]")
    axis.set_ylabel(r"$\sigma$ [fb]")
    axis.legend(fontsize=13)
    fig.tight_layout()
    fig.savefig(output_path)
    plt.close(fig)


def plot_nlo_pdf_family(family, results, output_folder):
    """Plot one NLO PDF family with the PDF4LHC21 reference uncertainty.

    Args:
        family: Key from :data:`NLO_PDF_FAMILIES`.
        results: Calculated NLO PDF family results.
        output_folder: Destination figure folder.
    """

    settings = NLO_PDF_FAMILIES[family]
    central, lower, upper = results[family]["band"]
    statistical = results[family]["statistical"]
    edges = central.axes[0].edges
    primary_settings = NLO_PDF_FAMILIES["PDF4LHC21"]
    primary_central, primary_lower, primary_upper = results["PDF4LHC21"][
        "band"
    ]
    primary_lower_ratio, primary_central_ratio, primary_upper_ratio = results[
        "PDF4LHC21"
    ]["ratio"]
    fig, axis = plt.subplots()
    if family != "PDF4LHC21":
        axis.fill_between(
            primary_central.axes[0].edges,
            step_values(primary_lower.view().value),
            step_values(primary_upper.view().value),
            step="post",
            facecolor="none",
            edgecolor=primary_settings["color"],
            hatch="///",
            linewidth=0.8,
            alpha=0.45,
            label="PDF4LHC21 68% CL uncertainty",
        )
    axis.stairs(
        central.view().value,
        edges,
        color=settings["color"],
        label=settings["label"],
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
        statistical_marker_centers(statistical, nominal_bins=VARIATION_BINS),
        statistical.view().value,
        yerr=np.sqrt(statistical.view().variance),
        color="black",
        linestyle="",
        marker=".",
        label="Statistical uncertainty",
    )
    axis.set_xlim(0, DILEPTON_MASS_PLOT_MAX)
    axis.set_xlabel(r"$m(e\mu)$ [GeV]")
    axis.set_ylabel(r"$\sigma$ [fb]")
    axis.legend(fontsize=13)
    fig.tight_layout()
    fig.savefig(
        os.path.join(output_folder, f"DiLeptonMassPDFVariations_{family}.png")
    )
    plt.close(fig)

    lower_ratio, central_ratio, upper_ratio = results[family]["ratio"]
    populated = central.view().value != 0
    lower_values = np.where(populated, lower_ratio.view().value, np.nan)
    central_values = np.where(populated, central_ratio.view().value, np.nan)
    upper_values = np.where(populated, upper_ratio.view().value, np.nan)
    primary_populated = primary_central.view().value != 0
    primary_lower_values = np.where(
        primary_populated,
        primary_lower_ratio.view().value,
        np.nan,
    )
    primary_central_values = np.where(
        primary_populated,
        primary_central_ratio.view().value,
        np.nan,
    )
    primary_upper_values = np.where(
        primary_populated,
        primary_upper_ratio.view().value,
        np.nan,
    )
    fig, axis = plt.subplots()
    axis.axhline(1.0, color="black", linewidth=1)
    axis.stairs(central_values, edges, color=settings["color"])
    axis.fill_between(
        edges,
        step_values(lower_values),
        step_values(upper_values),
        step="post",
        color=settings["color"],
        alpha=0.25,
    )
    if family != "PDF4LHC21":
        axis.fill_between(
            primary_central.axes[0].edges,
            step_values(primary_lower_values),
            step_values(primary_upper_values),
            step="post",
            facecolor="none",
            edgecolor=primary_settings["color"],
            hatch="///",
            linewidth=0.8,
            alpha=0.45,
            label="PDF4LHC21 68% CL uncertainty",
        )
        axis.legend(fontsize=12)
    axis.set_xlim(0, DILEPTON_MASS_PLOT_MAX)
    axis.set_ylim(
        *centered_ratio_limits(
            lower_values,
            central_values,
            upper_values,
            primary_lower_values,
            primary_central_values,
            primary_upper_values,
        )
    )
    axis.set_xlabel(r"$m(e\mu)$ [GeV]")
    axis.set_ylabel("PDF / central")
    fig.tight_layout()
    fig.savefig(
        os.path.join(
            output_folder,
            f"DiLeptonMassPDFVariations_Ratio_{family}.png",
        )
    )
    plt.close(fig)


def plot_pdf_reweight(histogram, output_path):
    """Plot a PDF4LHC21-over-CT09MCS reweight factor.

    Args:
        histogram: Reweight-factor histogram.
        output_path: Destination image path.
    """

    values = histogram.view().value
    errors = np.sqrt(histogram.view().variance)
    visible = np.isfinite(values)
    shown = np.where(visible, values, np.nan)
    fig, axis = plt.subplots()
    axis.stairs(
        shown,
        histogram.axes[0].edges,
        color="purple",
        label="PDF4LHC21 / CT09MCS",
    )
    axis.errorbar(
        statistical_marker_centers(histogram, nominal_bins=VARIATION_BINS),
        shown,
        yerr=np.where(visible, errors, np.nan),
        color="black",
        linestyle="",
        marker=".",
    )
    axis.set_xlim(0, DILEPTON_MASS_PLOT_MAX)
    axis.set_xlabel(r"$m(e\mu)$ [GeV]")
    axis.set_ylabel("PDF reweight factor")
    axis.legend(fontsize=14)
    fig.tight_layout()
    fig.savefig(output_path)
    plt.close(fig)


def plot_nlo_scale_variations(
    results,
    spectrum_output_path,
    ratio_output_path,
):
    """Plot an NLO seven-point scale spectrum and central-normalized envelope.

    Args:
        results: Calculated NLO scale results.
        spectrum_output_path: Destination spectrum image path.
        ratio_output_path: Destination scale-ratio image path.
    """

    central = results["central"]
    lower = results["lower"]
    upper = results["upper"]
    statistical = results["statistical"]
    edges = central.axes[0].edges
    fig, axis = plt.subplots()
    axis.stairs(
        central.view().value,
        edges,
        color="purple",
        label="PDF4LHC21 central",
    )
    axis.fill_between(
        edges,
        step_values(lower.view().value),
        step_values(upper.view().value),
        step="post",
        color="purple",
        alpha=0.25,
        label="Seven-point scale envelope",
    )
    axis.errorbar(
        statistical_marker_centers(statistical, nominal_bins=VARIATION_BINS),
        statistical.view().value,
        yerr=np.sqrt(statistical.view().variance),
        color="black",
        linestyle="",
        marker=".",
        label="Statistical uncertainty",
    )
    axis.set_xlim(0, DILEPTON_MASS_PLOT_MAX)
    axis.set_xlabel(r"$m(e\mu)$ [GeV]")
    axis.set_ylabel(r"$\sigma$ [fb]")
    axis.legend(fontsize=13)
    fig.tight_layout()
    fig.savefig(spectrum_output_path)
    plt.close(fig)

    central_values = central.view().value
    lower_ratio = np.full_like(central_values, np.nan, dtype=float)
    upper_ratio = np.full_like(central_values, np.nan, dtype=float)
    valid = central_values != 0
    np.divide(lower.view().value, central_values, out=lower_ratio, where=valid)
    np.divide(upper.view().value, central_values, out=upper_ratio, where=valid)
    fig, axis = plt.subplots()
    axis.axhline(1.0, color="black", linewidth=1)
    axis.fill_between(
        edges,
        step_values(lower_ratio),
        step_values(upper_ratio),
        step="post",
        color="purple",
        alpha=0.25,
    )
    axis.set_xlim(0, DILEPTON_MASS_PLOT_MAX)
    axis.set_ylim(0.8, 1.2)
    axis.set_xlabel(r"$m(e\mu)$ [GeV]")
    axis.set_ylabel("Scale / central")
    fig.tight_layout()
    fig.savefig(ratio_output_path)
    plt.close(fig)
