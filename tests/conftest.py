import os

import pytest


@pytest.fixture(autouse=True)
def _tests_dir(monkeypatch):
    monkeypatch.chdir(os.path.dirname(__file__))
