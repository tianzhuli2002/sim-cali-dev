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
    args.compare_cdi = config["special"].getboolean("compare_cdi")
    args.isRun2 = config["special"].getboolean("isRun2")
    args.fitherwig = config["special"].getboolean("fitherwig")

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
