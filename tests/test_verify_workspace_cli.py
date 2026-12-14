import json
import subprocess
import sys

import pytest

from scripts import verify_workspace


@pytest.mark.parametrize(
    ("strict_clean", "pip_result", "expected_report", "exit_code"),
    [
        (False, (0, ""), "PASS: pinned workspace verified (2 warning(s))\n", 0),
        (
            True,
            (1, "dependency diagnostic"),
            "ERROR: checkout is dirty\n"
            "ERROR: pip check failed:\ndependency diagnostic\n"
            "FAILED: 2 error(s), 2 warning(s)\n",
            1,
        ),
    ],
)
def test_workspace_report(
    tmp_path, monkeypatch, capsys, strict_clean, pip_result, expected_report, exit_code
):
    lock_path = tmp_path / "workspace.json"
    repository_config = {"path": "example"}
    lock_path.write_text(
        json.dumps(
            {
                "python": {"major_minor": f"{sys.version_info.major}.{sys.version_info.minor}"},
                "repositories": {"example": repository_config},
            }
        ),
        encoding="utf-8",
    )
    argv = ["verify_workspace.py", "--lock", str(lock_path)]
    if strict_clean:
        argv.append("--strict-clean")
    monkeypatch.setattr(sys, "argv", argv)

    def check_repository(name, config, strict):
        assert (name, config, strict) == ("example", repository_config, strict_clean)
        errors = ["checkout is dirty"] if strict else []
        return errors, ["first warning\ncontinued", "second warning"]

    def run(command, cwd):
        assert command == [sys.executable, "-m", "pip", "check"]
        assert cwd == verify_workspace.PROJECT_ROOT
        return pip_result

    monkeypatch.setattr(verify_workspace, "check_repository", check_repository)
    monkeypatch.setattr(verify_workspace, "run", run)

    assert verify_workspace.main() == exit_code
    captured = capsys.readouterr()
    assert captured.out == (
        f"workspace lock: {lock_path.resolve()}\n"
        f"python: {sys.version.split()[0]} ({sys.executable})\n"
        "WARNING: first warning\ncontinued\n"
        "WARNING: second warning\n"
        f"{expected_report}"
    )
    assert captured.err == ""


def test_missing_workspace_lock_exits_with_cli_error(tmp_path):
    missing = tmp_path / "missing.json"
    completed = subprocess.run(
        [sys.executable, verify_workspace.__file__, "--lock", str(missing)],
        capture_output=True,
        check=False,
        text=True,
    )

    assert completed.returncode == 2
    assert completed.stdout.startswith(f"ERROR: cannot read workspace lock {missing.resolve()}: ")
    assert len(completed.stdout.splitlines()) == 1
    assert completed.stderr == ""
