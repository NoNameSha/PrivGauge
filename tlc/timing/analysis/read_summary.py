"""Print the warm, cold and smaller-table timing summaries."""

from argparse import ArgumentParser
import os
from pathlib import Path


def main() -> None:
    parser = ArgumentParser(description=__doc__)
    parser.add_argument(
        "summary", type=Path, help="Directory with paired.csv, startup.csv and sizes.csv"
    )
    args = parser.parse_args()
    if not __debug__:
        parser.error("Run Python with assertions enabled")
    path = args.summary.resolve(strict=True)
    for name in ("paired.csv", "startup.csv", "sizes.csv"):
        if not (path / name).is_file():
            parser.error(f"Missing timing file {path / name}")

    # report.py changes the working directory on import.
    caller = Path.cwd()
    try:
        import report
    finally:
        os.chdir(caller)
    print("Warm and cold timings")
    primary = report.view(path / "paired.csv", path / "startup.csv", final=True)
    print("Smaller tables")
    smaller = report.view(path / "sizes.csv", None, final=True)
    if not primary or not smaller:
        parser.error("One or more timing summaries are empty")


if __name__ == "__main__":
    main()
