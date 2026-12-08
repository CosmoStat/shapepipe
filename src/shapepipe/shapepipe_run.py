#!/usr/bin/env python3

"""SHAPEPIPE RUN SCRIPT.

This script runs the shape measurement pipeline.

:Author: Samuel Farrens <samuel.farrens@cea.fr>

"""

from sys import exit

from shapepipe.run import run


def main(args=None):
    """Run the ShapePipe CLI entry point."""
    return run(args)


if __name__ == "__main__":
    exit(main())
