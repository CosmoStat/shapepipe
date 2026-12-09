"""UNIT TESTS FOR MODULE PACKAGE: GET_IMAGES.

This module contains unit tests for the module package
shapepipe.modules.get_images_package.get_images

:Author: Martin Kilbinger <martin.kilbinger@cea.fr>

"""

import logging
import os
import subprocess
from unittest import TestCase

from hypothesis import given
from hypothesis import strategies as st
import numpy as np
import numpy.testing as npt
import pytest

from shapepipe.modules.get_images_package import get_images


class GetImagesTestCase(TestCase):

    def setUp(self):

        self.number_tile = "123.456"
        self.number_exp = "2490092p"
        self.number_int = 123456

    def tearDown(self):

        self.number_tile = None
        self.number_exp = None
        self.number_int = None

    def test_in2out_pattern(self):

        npt.assert_string_equal(get_images.in2out_pattern(self.number_tile), "123-456")

        npt.assert_string_equal(get_images.in2out_pattern(self.number_exp), "2490092")

        npt.assert_raises(
            TypeError,
            get_images.in2out_pattern,
            self.number_int,
        )


@given(st.text(alphabet=st.characters(blacklist_categories=["Cs"])))
def test_in2out_pattern_is_idempotent(number):

    npt.assert_string_equal(
        get_images.in2out_pattern(get_images.in2out_pattern(number)),
        get_images.in2out_pattern(number),
    )


@given(st.text(alphabet=st.characters(blacklist_categories=["Cs"])))
def test_in2out_pattern_normalizes_filename_separators(number):

    transformed = get_images.in2out_pattern(number)

    assert "." not in transformed
    assert "_" not in transformed


class _FakeVcp:
    """Stand-in for ``subprocess.run`` returning the given exit codes in turn."""

    def __init__(self, returncodes):
        self.returncodes = list(returncodes)
        self.commands = []

    def __call__(self, command, **kwargs):
        self.commands.append(command)
        return subprocess.CompletedProcess(
            command, self.returncodes.pop(0), "", "ERROR:: node not found\n"
        )


def _vos_getter(n_try):
    return get_images.GetImages(
        "vos",
        "--certfile=proxy.pem  -L",
        [],
        None,
        [],
        [],
        [],
        logging.getLogger("test_get_images"),
        n_try=n_try,
    )


def test_vos_retries_then_links(tmp_path, monkeypatch):

    fake = _FakeVcp([1, 0])
    monkeypatch.setattr(get_images.subprocess, "run", fake)
    out_orig = tmp_path / "image.fits"
    out_renamed = tmp_path / "image-001.fits"

    _vos_getter(n_try=3).retrieve_one(
        "vos:cfis/image.fits", str(out_orig), str(out_renamed)
    )

    assert fake.commands == 2 * [
        [
            "vcp",
            "--certfile=proxy.pem",
            "-L",
            "vos:cfis/image.fits",
            str(out_orig),
        ]
    ]
    assert os.readlink(out_renamed) == str(out_orig)


def test_vos_failure_raises_without_linking(tmp_path, monkeypatch):

    fake = _FakeVcp([1, 1, 1])
    monkeypatch.setattr(get_images.subprocess, "run", fake)
    out_renamed = tmp_path / "image-001.fits"

    with pytest.raises(RuntimeError, match="vcp failed 3 times.*node not found"):
        _vos_getter(n_try=3).retrieve_one(
            "vos:cfis/image.fits",
            str(tmp_path / "image.fits"),
            str(out_renamed),
        )

    assert len(fake.commands) == 3
    assert not os.path.lexists(out_renamed)
