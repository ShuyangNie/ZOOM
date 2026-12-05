"""Install the reference API for documentation without scientific dependencies."""
from pathlib import Path
import re
import subprocess
import sys


def main():
    revision = Path(__file__).with_name("API_REVISION").read_text().strip()
    if not re.fullmatch(r"[0-9a-f]{40}", revision):
        raise ValueError("API_REVISION must contain a full Git commit hash.")
    source = f"https://codeload.github.com/SpaTrek/ZOOM/zip/{revision}"
    subprocess.run(
        [sys.executable, "-m", "pip", "install", "--no-deps", f"zoom @ {source}"],
        check=True,
    )


if __name__ == "__main__":
    main()
