"""Build a source package while an active browser-like socket exists nearby."""

import os
from pathlib import Path
import shutil
import socket
import subprocess
import tempfile


def main():
    repo = Path(__file__).resolve().parent.parent
    work = Path(os.environ.get("QUADTAIL_WORK", repo / ".work")).resolve()
    scratch = work / "tmp"
    scratch.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="check-socket-", dir=scratch) as tmp:
        source = Path(tmp) / "source"
        source.mkdir()
        for name in ("DESCRIPTION", "NAMESPACE", "LICENSE", "Makefile", ".Rbuildignore"):
            shutil.copy(repo / name, source)
        for name in ("R", "man", "inst", "tests"):
            shutil.copytree(repo / name, source / name)
        browser_dir = source / ".work" / "browser"
        browser_dir.mkdir(parents=True)
        (browser_dir / "SingletonCookie").symlink_to("removed-cookie")

        previous = Path.cwd()
        os.chdir(source)
        try:
            with socket.socket(socket.AF_UNIX) as browser:
                # Bind a short relative path because UNIX socket addresses are limited.
                browser.bind(".work/browser/SingletonSocket")
                browser.listen()
                subprocess.run(["make", "check", "WORK=.work/relative"], check=True)
        finally:
            os.chdir(previous)
    print("Package build passed with relative WORK and an active socket under .work/.")


if __name__ == "__main__":
    main()
