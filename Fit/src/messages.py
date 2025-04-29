class bcolors:
    """Colours to throw scary messages on screen"""

    INFO = "\033[95m"  # PURPLE
    OK = "\033[92m"  # GREEN
    WARNING = "\033[93m"  # YELLOW
    FAIL = "\033[91m"  # RED
    RESET = "\033[0m"  # RESET COLOR


def warn(message):
    print(bcolors.WARNING + "=== " + message + " ===" + bcolors.RESET)


def fail(message):
    print(bcolors.FAIL + "=== " + message + " ===" + bcolors.RESET)


def allgood(message):
    print(bcolors.OK + "=== " + message + " ===" + bcolors.RESET)


def info(message):
    print(bcolors.INFO + "=== " + message + " ===" + bcolors.RESET)
