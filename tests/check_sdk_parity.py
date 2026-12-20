"""Check the shared native SDK in a workspace or a supplied ecc-tools checkout."""

import argparse
from pathlib import Path
import sys


SIZER = Path(__file__).resolve().parents[1]
# The crash and result headers predate the operation-independent SDK directory.
TOOLS_HEADERS = {
    "CrashSignalHandler.hpp": "src/interface/python/ecos_native",
    "ToolResultWriter.hpp": "src/interface/python/ecos_native",
    "NativeToolError.hpp": "src/utility/ecos_diag",
}


def sibling():
    for relative in ("ecos-studio/ecc/chipcompiler/thirdparty/ecc-tools", "ecc-tools"):
        path = SIZER.parent / relative
        if path.is_dir():
            return path
    return None


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ecc-tools", type=Path, help="require this ecc-tools checkout")
    args = parser.parse_args()
    tools = args.ecc_tools or sibling()
    if tools is None:
        print("SKIP: no sibling ecc-tools checkout")
        return 0

    failures = 0
    for name, directory in TOOLS_HEADERS.items():
        local = SIZER / "src" / "ecos_diag" / name
        peer = tools / directory / name
        try:
            if local.read_bytes() == peer.read_bytes():
                print(f"PASS: {name} matches byte-for-byte")
                continue
            print(f"FAIL: {local} differs from {peer}", file=sys.stderr)
        except OSError as error:
            print(f"FAIL: {error}", file=sys.stderr)
        failures += 1
    return int(failures != 0)


if __name__ == "__main__":
    sys.exit(main())
