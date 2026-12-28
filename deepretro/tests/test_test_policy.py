"""Tests for offline defaults and the explicit integration opt-in."""

from __future__ import annotations

import os
from pathlib import Path
import subprocess
import sys

import pytest

TESTS_DIR = Path(__file__).parent

POLICY_PROBE = """import socket
from pathlib import Path
import pytest


def test_unit_network_is_blocked():
    with pytest.raises(RuntimeError, match="Network access is disabled"):
        socket.create_connection(("127.0.0.1", 1))
    with socket.socket() as connection:
        with pytest.raises(RuntimeError, match="Network access is disabled"):
            connection.connect(("127.0.0.1", 1))
        with pytest.raises(RuntimeError, match="Network access is disabled"):
            connection.connect_ex(("127.0.0.1", 1))


@pytest.mark.integration
def test_explicit_integration():
    with socket.create_server(("127.0.0.1", 0)) as server:
        socket.create_connection(server.getsockname()).close()
    Path("integration-ran").write_text("yes")
"""


def _run_pytest(
    tmp_path: Path, test_files: dict[str, str], *options: str, **env: str
) -> subprocess.CompletedProcess[str]:
    """Run a fresh pytest in ``tmp_path`` with our conftest and the given files."""
    files = {
        "conftest.py": (TESTS_DIR / "conftest.py").read_text(encoding="utf-8"),
        "pytest.ini": "[pytest]\nmarkers =\n    integration: x\n    slow: x\n",
        **test_files,
    }
    for name, text in files.items():
        (tmp_path / name).write_text(text, encoding="utf-8")
    environment: dict[str, str] = {**os.environ, "PYTEST_DISABLE_PLUGIN_AUTOLOAD": "1"}
    environment.pop("AZ_TEST_MODELS_DIR", None)
    environment.update(env)
    result = subprocess.run(
        [sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider", *options],
        cwd=tmp_path,
        env=environment,
        capture_output=True,
        text=True,
        timeout=60,
        check=False,
    )
    assert result.returncode in (0, 1), result.stdout + result.stderr
    return result


def test_unit_tests_cannot_open_sockets(tmp_path: Path) -> None:
    result = _run_pytest(
        tmp_path, {"test_probe.py": POLICY_PROBE}, "-m", "not integration"
    )

    assert "1 passed, 1 deselected" in result.stdout, result.stdout


def test_integration_tests_skip_without_run_integration_even_with_api_keys(
    tmp_path: Path,
) -> None:
    result = _run_pytest(
        tmp_path,
        {"test_probe.py": POLICY_PROBE},
        "-m",
        "integration",
        ANTHROPIC_API_KEY="not-a-real-key",
        OPENAI_API_KEY="not-a-real-key",
    )

    assert "1 skipped, 1 deselected" in result.stdout, result.stdout
    assert not (tmp_path / "integration-ran").exists()


def test_integration_tests_can_open_sockets_with_run_integration(
    tmp_path: Path,
) -> None:
    result = _run_pytest(tmp_path, {"test_probe.py": POLICY_PROBE}, "--run-integration")

    assert "2 passed" in result.stdout, result.stdout
    assert (tmp_path / "integration-ran").exists()


def test_unknown_marker_is_an_error_under_the_project_config(tmp_path: Path) -> None:
    (tmp_path / "test_typo.py").write_text(
        "import pytest\n\n@pytest.mark.integraton\ndef test_typo():\n    pass\n",
        encoding="utf-8",
    )
    project_config = TESTS_DIR.parent / "pyproject.toml"
    result = subprocess.run(
        [sys.executable, "-m", "pytest", "-p", "no:cacheprovider"]
        + ["-c", str(project_config), str(tmp_path)],
        capture_output=True,
        text=True,
        timeout=60,
        check=False,
    )

    assert "'integraton' not found in `markers` configuration option" in result.stdout
    assert result.returncode == 2  # pytest.ExitCode.INTERRUPTED: collection error


@pytest.mark.parametrize(
    "setup, message",
    [
        ("unset", "Set AZ_TEST_MODELS_DIR"),
        ("empty", "AZ_TEST_MODELS_DIR has no config.yml"),
        ("no-extra", "Install the deepretro az extra"),
    ],
)
def test_requested_az_search_fails_without_prerequisites(
    tmp_path: Path, setup: str, message: str
) -> None:
    """An explicit E2E run must fail if it cannot load the search models."""
    env = {} if setup == "unset" else {"AZ_TEST_MODELS_DIR": str(tmp_path)}
    source = (TESTS_DIR / "test_az_e2e.py").read_text(encoding="utf-8")
    if setup == "no-extra":
        (tmp_path / "config.yml").touch()
        source += "\nimport sys\nsys.modules['aizynthfinder'] = None\n"

    result = _run_pytest(
        tmp_path, {"test_az_e2e.py": source}, "--run-integration", **env
    )

    assert result.returncode == 1
    assert message in result.stdout, result.stdout
