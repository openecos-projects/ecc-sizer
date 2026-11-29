"""Exercise real native serialization, batching and mixed callback clocks."""
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

with tempfile.TemporaryDirectory() as temporary:
    root = Path(temporary)
    env = dict(os.environ)
    env.pop("ECC_REPLAY_MAX_DECISION_BATCHES", None)
    env.pop("ECC_REPLAY_CAPTURE_DIR", None)
    subprocess.run([sys.argv[1]], env=env, cwd=root, check=True)
    assert not list(root.iterdir())
    env["ECC_REPLAY_CAPTURE_DIR"] = ""
    subprocess.run([sys.argv[1]], env=env, cwd=root, check=True)
    assert not list(root.iterdir())

    env.update(ECC_REPLAY_CAPTURE_DIR=str(root), ECC_REPLAY_OFFSET_NS="123456")
    subprocess.run([sys.argv[1]], env=env, cwd=root, check=True)
    frames = sorted((json.loads(p.read_text()) for p in root.glob("*.json")), key=lambda f: f["sequence"])
    assert [f["sequence"] for f in frames] == list(range(6))
    patch, next_stage = frames[:2]
    assert (patch["phase"], patch["scope"], patch["state_domain"]) == (
        "changed", "patch", "native_committed"
    )
    assert set(patch["objects"]) == {"inst:moved", "inst:new_name", "inst:rewired"}
    assert patch["objects"]["inst:moved"]["bbox"] == [300, 400, 400, 500]
    assert patch["objects"]["inst:moved"]["pins"]["A"]["net"] == "other"
    assert patch["objects"]["inst:rewired"]["pins"]["A"]["net"] == "other"
    assert patch["objects"]["inst:new_name"]["name"] == "new_name"
    assert patch["remove"] == ["inst:old_name", "inst:removed"]
    assert next_stage["phase"] == "next_stage"
    assert set(next_stage["objects"]) == {"inst:moved"}
    assert next_stage["objects"]["inst:moved"]["bbox"] == [0, 0, 100, 100]
    assert next_stage["objects"]["inst:moved"]["pins"]["A"] == {"net": "other", "position": [15, 15]}
    assert all(a["elapsed_ns"] <= b["elapsed_ns"] for a, b in zip(frames, frames[1:]))
    assert frames[0]["elapsed_ns"] >= 123456
    decisions = frames[2:]
    assert sorted(len(f["metrics"]["decisions"]) for f in decisions) == [1, 1, 128, 128]
    assert all(f["scope"] == "patch" and f["state_domain"] == "candidate" and f["objects"] == {} for f in decisions)
    assert sum(f["metrics"]["accepted"] for f in decisions) == 130
    assert sum(f["metrics"]["reverted"] for f in decisions) == 128
    assert all(f["metrics"]["decisions"][0]["instance"].startswith('u"\\\n') for f in decisions)
    for limit, expected_batches in ((None, 16), ("2000", 16), ("2", 2), ("0", 0)):
        directory = root / f"cap-{limit}"
        directory.mkdir()
        env["ECC_REPLAY_CAPTURE_DIR"] = str(directory)
        if limit is not None:
            env["ECC_REPLAY_MAX_DECISION_BATCHES"] = limit
        subprocess.run([sys.argv[1], "stress"], env=env, cwd=root, check=True)
        records = [json.loads(p.read_text()) for p in directory.glob("*.json")]
        batches = [r["metrics"] for r in records if r["phase"] == "cell_candidate_batch"]
        summary, = [r["metrics"] for r in records if r["phase"] == "cell_candidate_summary"]
        assert len(batches) == expected_batches
        algorithms = [b["algorithm"] for b in batches]
        assert all(algorithms.count(a) <= 4 for a in algorithms)
        assert summary == {
            "total_trials": 8258, "accepted_trials": 4130, "reverted_trials": 4128,
            "suppressed_trials": 8258 - sum(len(b["decisions"]) for b in batches),
        }

    env.pop("ECC_REPLAY_MAX_DECISION_BATCHES")
    env["ECC_REPLAY_CAPTURE_DIR"] = str(root / "missing")
    subprocess.run([sys.argv[1]], env=env, cwd=root, check=True)
    assert not list(root.rglob("*.tmp"))

    for index, offset in enumerate(("", "not_a_number", "12ns", "9" * 30)):
        directory = root / f"offset-{index}"
        directory.mkdir()
        env.update(ECC_REPLAY_CAPTURE_DIR=str(directory), ECC_REPLAY_OFFSET_NS=offset)
        result = subprocess.run([sys.argv[1]], env=env, cwd=root, check=True, stderr=subprocess.PIPE)
        if offset:
            assert b"invalid ECC_REPLAY_OFFSET_NS" in result.stderr
        expected = [directory / f"sizer-0-{seq}.json" for seq in range(6)]
        assert sorted(directory.iterdir()) == expected
        for seq, path in enumerate(expected):
            assert json.loads(path.read_text())["sequence"] == seq

    # A fatal rename failure trips the process-wide circuit breaker.
    directory = root / "rename-failure"
    directory.mkdir()
    (directory / "sizer-0-1.json").mkdir()
    env.update(ECC_REPLAY_CAPTURE_DIR=str(directory), ECC_REPLAY_OFFSET_NS="0")
    result = subprocess.run([sys.argv[1], "stress"], env=env, cwd=root, check=True, capture_output=True)
    assert result.stderr.count(b"Replay capture failed:") == 1
    assert not list(directory.glob("*.tmp"))
    assert {p.name for p in directory.iterdir()} == {"sizer-0-0.json", "sizer-0-1.json", "error.json"}
    assert json.loads((directory / "error.json").read_text())["error"] == "sizer capture failed"
