"""CONFIGURATION FILE HANDLING.

This module defines methods for handling the pipeline configuration file.

:Author: Samuel Farrens <samuel.farrens@cea.fr>

"""

import os
import re
from configparser import ConfigParser, NoOptionError, NoSectionError

from shapepipe.modules import __module_list__

# Sections read by the pipeline itself; every other section configures a
# module run.
PIPELINE_SECTIONS = {"EXECUTION", "FILE", "JOB", "WORKER"}

# Section name of every module runner ShapePipe ships, e.g. "SEXTRACTOR_RUNNER".
RUNNER_SECTIONS = {name.removesuffix(".py").upper() for name in __module_list__}


# ``$VAR``, ``${VAR}`` or ``${VAR:-default}``.
_VAR_RE = re.compile(r"\$(?:\{(\w+)(?::-([^}]*))?\}|(\w+))")


def _expandvars_strict(value):
    """Expand Environment Variables Strictly.

    Expand environment variables in ``value``, raising an error if any
    referenced variable is unset instead of silently leaving the literal
    ``$VAR`` string in place. ``${VAR:-default}`` expands to ``default``
    when ``VAR`` is unset or empty, as in the shell. Each value is inserted
    as is, not expanded again.

    Parameters
    ----------
    value : str
        Configuration value possibly containing ``$VAR``, ``${VAR}`` or
        ``${VAR:-default}`` references

    Returns
    -------
    str
        Value with all environment variables expanded

    Raises
    ------
    ValueError
        If a referenced environment variable without a default is not set,
        or a ``${`` opens none of the forms above (``${VAR-x}``,
        ``${VAR:=x}``, ``${ VAR }``)

    """
    if "${" in _VAR_RE.sub("", value):
        raise ValueError(
            f"Config value '{value}' has a '${{' that is not $VAR, ${{VAR}}"
            + " or ${VAR:-default}."
        )
    unset = []

    def substitute(match):
        braced, default, bare = match.groups()
        name = braced or bare
        env = os.environ.get(name)
        if default is not None:
            return env or default
        if env is None:
            unset.append(name)
            return match.group(0)
        return env

    expanded = _VAR_RE.sub(substitute, value)
    if unset:
        raise ValueError(
            f"Environment variable(s) {', '.join(sorted(set(unset)))} "
            + f"referenced in config value '{value}' not set."
        )
    return expanded


_UNSET = object()


class CustomParser(ConfigParser):
    """Custom Parser.

    This class adds functionality to the ``ConfigParser`` class.

    """

    def getexpanded(self, section, option, **kwargs):
        """Get Expanded.

        This method expands enviroment varibles obtaiened using the get method.

        Parameters
        ----------
        section : str
            Configuration file section
        option : str
            Configuration file option

        Returns
        -------
        str
            Expanded enviroment variables

        """
        return self._get(section, _expandvars_strict, option, **kwargs)

    def getexpandedboolean(self, section, option, *, fallback=_UNSET, **kwargs):
        """Get Expanded Boolean.

        Expand environment variables in the value, then read it as a boolean
        the way ``getboolean`` does. As with ``getboolean``, ``fallback`` is
        returned unconverted when the option or section is absent.

        Parameters
        ----------
        section : str
            Configuration file section
        option : str
            Configuration file option

        Returns
        -------
        bool
            The expanded value as a boolean

        """
        try:
            value = self.getexpanded(section, option, **kwargs)
        except (NoSectionError, NoOptionError):
            if fallback is _UNSET:
                raise
            return fallback
        return self._convert_to_boolean(value)

    def getlist(self, section, option, delimiter=",", **kwargs):
        """Get List.

        This method retrieves a list of strings separated by a given
        delimiter.

        Parameters
        ----------
        section : str
            Configuration file section
        option : str
            Configuration file option
        delimiter : str, optional
            Delimiter between list entries, default is ','

        Returns
        -------
        list
            List of strings

        """
        return [
            opt.strip()
            for opt in self.getexpanded(
                section,
                option,
                **kwargs,
            ).split(delimiter)
        ]


class SetUpParser(object):
    """Set Up Parser.

    This class sets up an instance of ``CustomParser`` and checks the
    pipeline related parameters.

    Parameters
    ----------
    file_name : str
        Configuration file name

    """

    def __init__(self, file_name):

        self.file_name = file_name
        self.config = CustomParser()

    @property
    def file_name(self):
        """Set file name.

        This sets the configuration file name.

        Raises
        ------
        IOError
            For non existent configuration file

        """
        return self._file_name

    @file_name.setter
    def file_name(self, value):

        if not os.path.exists(value):
            raise IOError(f"Configuration file {value} does not exist.")

        self._file_name = value

    def _set_defaults(self):
        """Set Defaults.

        Set default configuration options.

        """
        if not self.config.has_option("DEFAULT", "RUN_NAME"):
            self.config.set("DEFAULT", "RUN_NAME", "shapepipe_run")

        if not self.config.has_option("DEFAULT", "RUN_DATETIME"):
            self.config.set("DEFAULT", "RUN_DATETIME", "True")

        if not self.config.has_option("DEFAULT", "VERBOSE"):
            self.config.set("DEFAULT", "VERBOSE", "True")

    def _set_execution_options(self):
        """Set Execution Options.

        This method checks the execution options in the configuration file.

        Raises
        ------
        RuntimeError
            For no module runner specified
        ImportError
            For non-existent module runner

        """
        if not self.config.has_option("EXECUTION", "MODULE"):
            raise RuntimeError("No module(s) specified")

        if not self.config.has_option("EXECUTION", "MODE"):
            self.config.set("EXECUTION", "MODE", "smp")

    def _set_file_options(self):
        """Set File Options.

        This module checks the file options in the configuration file.

        Raises
        ------
        RuntimeError
            For no input directory specified
        OSError
            For non-existent input directory
        RuntimeError
            For no output directory specified
        OSError
            For non-existent output directory

        """
        if not self.config.has_option("FILE", "LOG_NAME"):
            self.config.set("FILE", "LOG_NAME", "shapepipe")

        if not self.config.has_option("FILE", "RUN_LOG_NAME"):
            self.config.set("FILE", "RUN_LOG_NAME", "shapepipe_runs")

        if not self.config.has_option("FILE", "INPUT_DIR"):
            raise RuntimeError("Not input directory specified")

        if not self.config.has_option("FILE", "OUTPUT_DIR"):
            raise RuntimeError("Not output directory specified")

        elif not os.path.isdir(self.config.getexpanded("FILE", "OUTPUT_DIR")):
            raise OSError(
                f'Directory {self.config.getexpanded("FILE", "OUTPUT_DIR")} '
                + "not found."
            )

        if not self.config.has_option("FILE", "CORRECT_FILE_PATTERN"):
            self.config.set("FILE", "CORRECT_FILE_PATTERN", "True")

        if not self.config.has_option("FILE", "KEEP_INPUT_LIST"):
            self.config.set("FILE", "KEEP_INPUT_LIST", "False")

    def _set_worker_options(self):
        """Set Worker Options.

        This module checks the worker options in the configuration file.

        """
        if not self.config.has_section("WORKER"):
            self.config.add_section("WORKER")

        if not self.config.has_option("WORKER", "PROCESS_PRINT_LIMIT"):
            self.config.set("WORKER", "PROCESS_PRINT_LIMIT", "200")

    def _check_module_sections(self):
        """Check Module Sections.

        Check that every section other than the pipeline sections configures
        a module run. A module listed once in ``MODULE`` reads
        ``[<MODULE>]``; a module listed n times reads ``[<MODULE>_RUN_1]`` to
        ``[<MODULE>_RUN_<n>]``. Sections of shipped runners absent from
        ``MODULE`` are allowed, so a config can hold settings for runners it
        switches in and out.

        Raises
        ------
        ValueError
            For a section that no module run reads

        """
        modules = [
            module.upper()
            for module in self.config.getlist("EXECUTION", "MODULE")
            if module
        ]
        module_sections = {
            module: (
                [module]
                if modules.count(module) == 1
                else [
                    f"{module}_RUN_{call}"
                    for call in range(1, modules.count(module) + 1)
                ]
            )
            for module in modules
        }
        run_sections = set().union(*module_sections.values())

        for section in self.config.sections():
            if section in PIPELINE_SECTIONS or section in run_sections:
                continue
            runner = re.sub(r"_RUN_\d+$", "", section)
            if runner in module_sections:
                expected = ", ".join(f"[{s}]" for s in module_sections[runner])
                raise ValueError(
                    f"Config section [{section}] is read by no run of "
                    f"{runner.lower()} in MODULE; expected {expected}."
                )
            if runner not in RUNNER_SECTIONS:
                raise ValueError(
                    f"Unknown config section [{section}]: neither a pipeline "
                    f"section {sorted(PIPELINE_SECTIONS)} nor a module runner."
                )

    def get_parser(self):
        """Get Parser.

        Return a configuration file parser instance.

        Returns
        -------
        CustomParser
            Custom configuration file parser

        """
        self.config.read(self.file_name)
        self._set_defaults()
        self._set_execution_options()
        self._check_module_sections()
        self._set_file_options()
        self._set_worker_options()

        return self.config


def create_config_parser(file_name):
    """Create Configuration Parser.

    This function creates a configuration file parser instance.

    Parameters
    ----------
    file_name : str
        Configuration file name

    Returns
    -------
    CustomParser
        Custom configuration file parser

    """
    parser = SetUpParser(file_name).get_parser()
    parser.file_name = file_name

    return parser
