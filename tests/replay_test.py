"""Verify OpenDB algorithm-state patches and writer failure handling."""
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile


def frame_paths(directory, offset, sequences=(0, 1)):
    paths = sorted(directory.glob(f"sizer-*-{offset}-*.json"))
    assert len(paths) == len(sequences)
    pid = paths[0].name.split("-")[1]
    assert pid.isdecimal() and int(pid) > 0
    assert paths == [directory / f"sizer-{pid}-{offset}-{seq}.json" for seq in sequences]
    return paths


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
        expected = frame_paths(directory, 0)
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
        expected = frame_paths(directory, offset)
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
    env.update(ECC_REPLAY_CAPTURE_DIR=str(directory), ECC_REPLAY_OFFSET_NS="0")
    result = subprocess.run([sys.argv[1], "expect-write-failure"], env=env, cwd=root, check=True, capture_output=True)
    assert result.stderr.count(b"Replay capture failed:") == 1
    assert not list(directory.glob("*.tmp"))
    first_frame, blocked_target = frame_paths(directory, 0)
    assert first_frame.is_file() and blocked_target.is_dir()
    assert set(directory.iterdir()) == {first_frame, blocked_target, directory / "error.json"}
    assert json.loads((directory / "error.json").read_text())["error"] == "sizer capture failed"

    for hook in ("capture", "remember"):
        directory = root / f"{hook}-failure"
        directory.mkdir()
        env["ECC_REPLAY_CAPTURE_DIR"] = str(directory)
        error_marker = directory / "error.json"
        with error_marker.open("w+", encoding="utf-8") as previous_marker:
            previous_marker.write('{"error":"previous marker"}')
            previous_marker.flush()
            result = subprocess.run(
                [sys.argv[1], f"expect-{hook}-failure"], env=env, cwd=root,
                check=True, capture_output=True,
            )
            previous_marker.seek(0)
            assert json.load(previous_marker)["error"] == "previous marker"
        assert result.stderr.count(b"Replay capture failed:") == 1
        first_frame, = frame_paths(directory, 0, (0,))
        assert set(directory.iterdir()) == {first_frame, error_marker}
        frame = json.loads(first_frame.read_text())
        assert frame["phase"] == "before_failure"
        assert json.loads(error_marker.read_text())["error"] == "sizer capture failed"

    directory = root / "same-offset"
    directory.mkdir()
    env.update(ECC_REPLAY_CAPTURE_DIR=str(directory), ECC_REPLAY_OFFSET_NS="0")
    expected_name = (
        b'cell\t_"_\\_\xc2\xa2_\xe4\xb8\xad_\xf0\x9f\x98\x80'
        b'_\xff_\xed\xa0\x80_\xf4\x90\x80\x80_\xe2\x82'
    ).decode("utf-8", errors="replace")
    previous_frames = {}
    for _ in range(2):
        with subprocess.Popen([sys.argv[1], "utf8"], env=env, cwd=root) as process:
            assert process.wait() == 0
        for frame_path, contents in previous_frames.items():
            assert frame_path.read_bytes() == contents
        for sequence in range(2):
            frame_path = directory / f"sizer-{process.pid}-0-{sequence}.json"
            assert frame_path not in previous_frames
            frame = json.loads(frame_path.read_text(encoding="utf-8"))
            assert frame["sequence"] == sequence
            if sequence == 0:
                assert frame["objects"][f"inst:{expected_name}"]["name"] == expected_name
                assert b"\\uFFFD" in frame_path.read_bytes()
            previous_frames[frame_path] = frame_path.read_bytes()
        assert set(directory.iterdir()) == set(previous_frames)
