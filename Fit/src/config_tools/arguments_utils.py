import configparser
import argparse
import ast


def args_from_config(args, parser):
    """read arguments from setting config file
    and overwrite and return args"""

    config = configparser.ConfigParser()
    config.read(args.settings_file)

    # 1. Set default arguments such as dirs and template
    defaults = {}
    defaults.update(dict(config.items("defaults")))
    parser.set_defaults(**defaults)
    args = parser.parse_args()  # Overwrite arguments

    # 2. Set jet pt binning for calibration
    jet_pt = {}
    jet_pt.update(dict(config.items("jet_pt")))
    args.jet_pt = {key: ast.literal_eval(value) for key, value in jet_pt.items()}

    #2.1 Set bLep_split_var_bins (unbinned b-enhanced split) binning for norm factors
    bLep_split_var_bins = {}
    bLep_split_var_bins.update(dict(config.items("bLep_split_var_bins")))
    args.bLep_split_var_bins = {key: ast.literal_eval(value) for key, value in bLep_split_var_bins.items()}

    # 3. Set working points for calibration
    working_points = {}
    working_points.update(dict(config.items("working_points")))
    args.working_points = {
        key: ast.literal_eval(value) for key, value in working_points.items()
    }

    # 4. special treatment of booleans
    args.split = config["special"].getboolean("split")
    args.doEffPlot = config["special"].getboolean("doEffPlot")
    args.doPCBT = config["special"].getboolean("doPCBT")
    args.float_PCBT_antiSF = config["special"].getboolean("float_PCBT_antiSF")
    args.float_SFlight_65WP = config["special"].getboolean("float_SFlight_65WP")
    args.fixed_SFcharm = config["special"].getboolean("fix_SFcharm")
    args.fixed_SFlight = config["special"].getboolean("fix_SFlight")
    args.fixed_SFbottom = config["special"].getboolean("fix_SFbottom")
    args.fixed_NFlight = config["special"].getboolean("fix_NFlight")
    args.fixed_NFcharm = config["special"].getboolean("fix_NFcharm")
    args.fixed_NFbottom = config["special"].getboolean("fix_NFbottom")
    args.isRun2 = config["special"].getboolean("isRun2")
    args.fitherwig = config["special"].getboolean("fitHerwig")
    args.fitasimov = config["special"].getboolean("fitAsimov")
    
    # 5. inputs for cdi comparison plot
    args.cdi_txt = config["cdi_tools"]["cdi_txt"]
    args.local_cdi_txt = config["cdi_tools"].getboolean("local_cdi_txt")
    args.compare_cdi   = config["cdi_tools"].getboolean("compare_cdi")
    args.b_jets_cdi = config["cdi_tools"]["b_jets_cdi"] 
    args.c_jets_cdi = config["cdi_tools"]["c_jets_cdi"] 
    args.l_jets_cdi = config["cdi_tools"]["l_jets_cdi"] 

    return args


def parser_arguments():
    parser = argparse.ArgumentParser(
        description="Input arguments defined in settings.ini file"
    )
    parser.add_argument(
        "--settings_file",
        type=str,
        required=True,
        help="Configuration files with script settings in ini standard",
    )

    return parser
