import logging
import os
import platform
import tracemalloc

import annorefine
import buscolite
import gapmm2
import gfftk

from . import __version__
from .utilities import human_readable_size

green = "\033[92m"
END = "\033[0m"


class CustomFormatter(logging.Formatter):
    green = "\033[92m"
    grey = "\x1b[38;20m"
    yellow = "\x1b[33;20m"
    red = "\x1b[31;20m"
    bold_red = "\x1b[31;1m"
    reset = "\x1b[0m"
    end = "\033[0m"
    date_format = green + "%(asctime)s " + end
    msg_format = "%(message)s"
    file_format = "%(asctime)s %(message)s"

    FORMATS = {
        logging.DEBUG: date_format + grey + msg_format + reset,
        logging.INFO: date_format + grey + msg_format + reset,
        logging.WARNING: date_format + yellow + msg_format + reset,
        logging.ERROR: date_format + red + msg_format + reset,
        logging.CRITICAL: date_format + bold_red + msg_format + reset,
    }
    FILE_FORMATS = {
        logging.DEBUG: file_format,
        logging.INFO: file_format,
        logging.WARNING: file_format,
        logging.ERROR: file_format,
        logging.CRITICAL: file_format,
    }

    FORMATTERS = {
        level: logging.Formatter(fmt, datefmt="[%b %d %I:%M %p]")
        for level, fmt in FORMATS.items()
    }

    def format(self, record):
        formatter = self.FORMATTERS.get(record.levelno, self.FORMATTERS[logging.INFO])
        return formatter.format(record)


class FileFormatter(logging.Formatter):
    file_format = "%(asctime)s %(message)s"

    FILE_FORMATS = {
        logging.DEBUG: file_format,
        logging.INFO: file_format,
        logging.WARNING: file_format,
        logging.ERROR: file_format,
        logging.CRITICAL: file_format,
    }
    FORMATTERS = {
        level: logging.Formatter(fmt, datefmt="[%b %d %I:%M %p]")
        for level, fmt in FILE_FORMATS.items()
    }

    def format(self, record):
        formatter = self.FORMATTERS.get(record.levelno, self.FORMATTERS[logging.INFO])
        return formatter.format(record)


def _clear_handlers(logger):
    for handler in list(logger.handlers):
        logger.removeHandler(handler)
        try:
            handler.close()
        except Exception:
            pass


def startLogging(logfile=False):
    """
    Start logging with a custom formatter and optional file handler.

    This function initializes logging with a custom formatter for console output.
    If a logfile path is provided, it also sets up a file handler to log messages
    to the specified file. Existing handlers on the module logger are cleared and
    closed to avoid duplicate log lines and leaked file descriptors.

    Parameters:
    - logfile (str, optional): Path to a log file. If provided, logs will be written to this file.

    Returns:
    - logging.Logger: Configured logger object for logging.
    """
    if not tracemalloc.is_tracing():
        tracemalloc.start()
    logger = logging.getLogger(__name__)
    logger.setLevel(logging.DEBUG)
    logger.propagate = False
    _clear_handlers(logger)
    sth = logging.StreamHandler()
    sth.setLevel(logging.INFO)
    sth.setFormatter(CustomFormatter())
    logger.addHandler(sth)
    if logfile:
        # remove if exists else will just keep appending
        if os.path.isfile(logfile):
            os.remove(logfile)
        fhnd = logging.FileHandler(logfile)
        fhnd.setLevel(logging.DEBUG)
        fhnd.setFormatter(FileFormatter())
        logger.addHandler(fhnd)
    return logger


def system_info(log):
    """
    Log system information including Python version and versions of funannotate2 and core dependencies.

    This function logs the current Python version along with the versions of funannotate2,
    gfftk, buscolite, gapmm2, and annorefine packages. It uses the provided logging function
    to output the information.

    Parameters:
    - log (function): A logging function to output the system information.

    Returns:
    - None
    """
    log(
        "Python v{}; funannotate2 v{}; gfftk v{}; buscolite v{}; gapmm2 v{}; annorefine v{}".format(
            platform.python_version(),
            __version__,
            gfftk.__version__,
            buscolite.__version__,
            gapmm2.__version__,
            annorefine.__version__,
        )
    )


def finishLogging(log, module):
    """
    Stop memory tracing, calculate peak memory usage, and log the module's completion.

    This function stops the memory tracing initiated by `tracemalloc`, calculates the peak
    memory usage during the module's execution, and logs this information using the provided
    logging function.

    Parameters:
    - log (function): A function used for logging messages.
    - module (str): The name of the module that has finished execution.

    Returns:
    - None
    """
    if tracemalloc.is_tracing():
        _, peak = tracemalloc.get_traced_memory()
        tracemalloc.stop()
    else:
        peak = 0
    log(
        "{} module finished: peak memory usage={}".format(
            module, human_readable_size(peak)
        )
    )
    _clear_handlers(logging.getLogger(__name__))


def log_dependencies(script=False):
    return 0
