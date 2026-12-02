'''  Provides a series of functions and classes to use in my physics analysis.

Provides a series of functions and classes to use in my physics analysis.
'''

# Imports
# Standard Library Packages
import argparse
import pdb
import os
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
from hepunits.units import GeV

# General Plotting Settings
matplotlib.use('AGG') # Change matplotlib backend
# Load style sheet
plt.style.use(hep.style.LHCb2)  # or ATLAS/LHCb2

CT09MCS_NLO_BRANCH_ALIASES = ("PDF_variation", "PDFVariation")
CT09MCS_LO_BRANCH = "NominalWeight"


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


def build_ww_selected_bare_dileptons(tree):
    """Build Bare WW dileptons and the forward e-mu selection mask.

    The negative lepton is read from ``BareLepton`` and the positive
    antilepton from ``BareAntiLepton``. The selection requires both leptons
    in ``2.2 < eta < 4.4``, electron ``pT > 30 GeV``, muon ``pT > 25 GeV``,
    opposite-sign e-mu flavor, and ``deltaR > 0.1``.

    Args:
        tree (ak.Array): One chunk of the WW ROOT tree.

    Returns:
        tuple[ak.Array, ak.Array]: All Bare dileptons and the selection mask.
    """

    negative_lepton = make_particle_vector(tree["BareLepton"])
    positive_antilepton = make_particle_vector(tree["BareAntiLepton"])
    dilepton = negative_lepton + positive_antilepton

    muon = ak.where(
        abs(negative_lepton.pid) == 13,
        negative_lepton,
        positive_antilepton,
    )
    electron = ak.where(
        abs(negative_lepton.pid) == 11,
        negative_lepton,
        positive_antilepton,
    )
    acceptance_mask = (
        (negative_lepton.eta > 2.2)
        & (negative_lepton.eta < 4.4)
        & (positive_antilepton.eta > 2.2)
        & (positive_antilepton.eta < 4.4)
    )
    emu_mask = (
        ((negative_lepton.pid == 13) & (positive_antilepton.pid == -11))
        | ((negative_lepton.pid == 11) & (positive_antilepton.pid == -13))
    )
    transverse_momentum_mask = (electron.pt / GeV > 30) & (muon.pt / GeV > 25)
    separation_mask = abs(negative_lepton.deltaR(positive_antilepton)) > 0.1
    selection_mask = (
        acceptance_mask & emu_mask & transverse_momentum_mask & separation_mask
    )
    return dilepton, selection_mask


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

    if level not in {"Born", "Bare"}:
        raise ValueError(f"Unsupported lepton level: {level}")
    lepton = make_particle_vector(tree[f"{level}Lepton"])
    antilepton = make_particle_vector(tree[f"{level}AntiLepton"])
    return lepton + antilepton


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
        axs.text(0, 1.01, "$\mathcal{L} = " + f"{luminosity}" + "fb^{-1}$",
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
        axs.text(0.8, 1.01, "$\mathcal{L} = " + f"{luminosity}" + "fb^{-1}$",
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
        plt.text(0, 1.01, "$\mathcal{L} = " + f"{luminosity}" + "fb^{-1}$",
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
    """ Divides two bh histograms with binomial errors.

    Divides two bh histograms, assuming the same binning scheme, binwise.
    Independent or binomial errors can be used.

    Args:
        num_hist (bh.histogram): Numerator histogram.
        denom_hist (bh.histogram): Denominator histogram.
        error_type (str): The type of error propogation to be used.  The
            current options are: uncorrelated, binomial, and pass-through.
            Pass-through refers to dividing the existing variance by the
            denominator histogram value.

    Returns:
        div_hist (bh.histogram): num_hist / denom_hist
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
        if denom_value == 0:
            continue
            warnings.warn(f"Denominator value of zero in hist: {denom_hist}")
        div_value = num_value / denom_value
        # print(div_val_array[index])
        if error_type == "binomial":
            div_var = np.square(
                (1/denom_value)
                * np.sqrt(
                    num_value
                    * (1- (num_value / denom_value))
                )
            )
        elif error_type == "uncorrelated":
            div_var = np.square(
                np.abs(num_value / denom_value)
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
        index_list = get_index(index, original_shape)
        div_hist[index_list] = [div_value, div_var]
    div_hist.view().reshape(original_shape)
    return(div_hist)


    # div_hist = bh.Histogram(
    #     bh.axis.Variable(num_hist.axes[0].edges),
    #     storage=bh.storage.Weight()
    # )
    # for ihist_bin in range(len(num_hist.view())):
    #     num_value = num_hist[ihist_bin].value
    #     num_var = num_hist[ihist_bin].variance
    #     denom_value = denom_hist[ihist_bin].value
    #     denom_var = denom_hist[ihist_bin].variance
    #     if denom_value == 0:
    #         continue
    #         warnings.warn(f"Denominator value of zero in hist: {denom_hist}")
    #     bin_value = num_value / denom_value
    #     if binomial_error:
    #         bin_error = (
    #             (1/denom_value)
    #             * np.sqrt(
    #                 num_value
    #                 * (1- (num_value / denom_value))
    #             )
    #         )
    #         other_form = (
    #             np.abs((((1 - 2 * num_value / denom_value) * num_var) + (num_value**2 * denom_var / denom_value**2)) / denom_value**2)
    #         )
    #         print(f"Bin: {ihist_bin}")
    #         print(f"Numerator Content: {num_hist[ihist_bin].value}")
    #         print(f"Denominator Content: {denom_hist[ihist_bin].value}")
    #         print(f"Numerator Variance: {num_hist[ihist_bin].variance}")
    #         print(f"Denominator Variance: {denom_hist[ihist_bin].variance}")
    #         print(f"Normal: {bin_error}")
    #         print(f"New: {other_form}")
    #     else:
    #         bin_error = (
    #             (num_value / denom_value)
    #             * np.sqrt(
    #                 (np.sqrt(num_var) / num_value)**2
    #                 + (np.sqrt(denom_var) / denom_value)**2
    #             )
    #         )
    #     div_hist[ihist_bin] = [bin_value, bin_error]
    return(div_hist)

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

