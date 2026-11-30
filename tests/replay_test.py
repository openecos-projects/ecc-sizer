"""Verify OpenDB algorithm-state patches and writer failure handling."""
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

with tempfile.TemporaryDirectory() as temporary:
    root = Path(temporary)
    env = dict(os.environ)
    env.pop("ECC_REPLAY_CAPTURE_DIR", None)
    subprocess.run([sys.argv[1]], env=env, cwd=root, check=True)
    assert not list(root.iterdir())
    env["ECC_REPLAY_CAPTURE_DIR"] = ""
    subprocess.run([sys.argv[1]], env=env, cwd=root, check=True)
    assert not list(root.iterdir())

    env.update(ECC_REPLAY_CAPTURE_DIR=str(root), ECC_REPLAY_OFFSET_NS="123456")
    subprocess.run([sys.argv[1]], env=env, cwd=root, check=True)
    frames = sorted((json.loads(p.read_text()) for p in root.glob("*.json")), key=lambda f: f["sequence"])
    assert [f["sequence"] for f in frames] == list(range(2))
    patch, next_stage = frames
    assert (patch["phase"], patch["scope"], patch["state_domain"]) == (
        "design_repair_complete", "patch", "algorithm_state"
    )
    assert set(patch["objects"]) == {
        "inst:inserted", "inst:moved", "inst:new_name", "inst:resized", "inst:rewired"
    }
    assert patch["objects"]["inst:inserted"]["master"] == "BUF"
    assert patch["objects"]["inst:resized"]["master"] == "BUF_X2"
    assert patch["objects"]["inst:resized"]["bbox"] == [0, 0, 200, 100]
    assert patch["objects"]["inst:moved"]["bbox"] == [300, 400, 400, 500]
    assert patch["objects"]["inst:moved"]["pins"]["A"]["net"] == "other"
    assert patch["objects"]["inst:rewired"]["pins"]["A"]["net"] == "other"
    assert patch["objects"]["inst:new_name"]["name"] == "new_name"
    assert patch["remove"] == ["inst:old_name", "inst:removed"]
    assert (next_stage["phase"], next_stage["scope"], next_stage["state_domain"]) == (
        "setup_repair_complete", "patch", "algorithm_state"
    )
    assert set(next_stage["objects"]) == {"inst:moved"}
    assert next_stage["objects"]["inst:moved"]["bbox"] == [0, 0, 100, 100]
    assert next_stage["objects"]["inst:moved"]["pins"]["A"] == {"net": "other", "position": [15, 15]}
    assert all(a["elapsed_ns"] <= b["elapsed_ns"] for a, b in zip(frames, frames[1:]))
    assert frames[0]["elapsed_ns"] >= 123456
    env["ECC_REPLAY_CAPTURE_DIR"] = str(root / "missing")
    subprocess.run([sys.argv[1]], env=env, cwd=root, check=True)
    assert not list(root.rglob("*.tmp"))

    for index, offset in enumerate(("", "not_a_number", "12ns", "9" * 30, "-123456")):
        directory = root / f"offset-{index}"
        directory.mkdir()
        env.update(ECC_REPLAY_CAPTURE_DIR=str(directory), ECC_REPLAY_OFFSET_NS=offset)
        result = subprocess.run([sys.argv[1]], env=env, cwd=root, check=True, stderr=subprocess.PIPE)
        if offset:
            assert b"invalid ECC_REPLAY_OFFSET_NS" in result.stderr
        expected = [directory / f"sizer-0-{seq}.json" for seq in range(2)]
        assert sorted(directory.iterdir()) == expected
        for seq, path in enumerate(expected):
            frame = json.loads(path.read_text())
            assert frame["sequence"] == seq
            assert frame["elapsed_ns"] >= 0

    for label, offset, mode in (
        ("max-offset", 2**63 - 1, []),
        ("null-without-initialize", 123456, ["null-without-initialize"]),
    ):
        directory = root / label
        directory.mkdir()
        env.update(ECC_REPLAY_CAPTURE_DIR=str(directory), ECC_REPLAY_OFFSET_NS=str(offset))
        result = subprocess.run(
            [sys.argv[1], *mode], env=env, cwd=root, check=True, capture_output=True,
        )
        assert b"invalid ECC_REPLAY_OFFSET_NS" not in result.stderr
        expected = [directory / f"sizer-{offset}-{seq}.json" for seq in range(2)]
        assert sorted(directory.iterdir()) == expected
        frames = [json.loads(path.read_text()) for path in expected]
        assert [frame["phase"] for frame in frames] == [
            "design_repair_complete", "setup_repair_complete",
        ]
        assert "inst:moved" in frames[0]["objects"]
        assert all(offset <= frame["elapsed_ns"] <= 2**63 - 1 for frame in frames)

    # A fatal rename failure trips the process-wide circuit breaker.
    directory = root / "rename-failure"
    directory.mkdir()
    (directory / "sizer-0-1.json").mkdir()
    env.update(ECC_REPLAY_CAPTURE_DIR=str(directory), ECC_REPLAY_OFFSET_NS="0")
    result = subprocess.run([sys.argv[1], "expect-write-failure"], env=env, cwd=root, check=True, capture_output=True)
    assert result.stderr.count(b"Replay capture failed:") == 1
    assert not list(directory.glob("*.tmp"))
    assert {p.name for p in directory.iterdir()} == {"sizer-0-0.json", "sizer-0-1.json", "error.json"}
    assert json.loads((directory / "error.json").read_text())["error"] == "sizer capture failed"

    for hook in ("capture", "remember"):
        directory = root / f"{hook}-failure"
        directory.mkdir()
        env["ECC_REPLAY_CAPTURE_DIR"] = str(directory)
        result = subprocess.run(
            [sys.argv[1], f"expect-{hook}-failure"], env=env, cwd=root,
            check=True, capture_output=True,
        )
        assert result.stderr.count(b"Replay capture failed:") == 1
        assert {p.name for p in directory.iterdir()} == {"sizer-0-0.json", "error.json"}
        frame = json.loads((directory / "sizer-0-0.json").read_text())
        assert frame["phase"] == "before_failure"
        assert json.loads((directory / "error.json").read_text())["error"] == "sizer capture failed"
