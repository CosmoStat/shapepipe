"""A job's time limit is optional."""

import time

import pytest

from shapepipe.pipeline.timeout import with_timeout


def test_no_limit_runs_the_job():
    assert with_timeout(None, "log")(lambda: "done")() == "done"


def test_a_job_over_its_limit_stops():
    with pytest.raises(TimeoutError, match="exceeded 1s"):
        with_timeout(1, "log")(time.sleep)(5)
