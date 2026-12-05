"""Network-only launcher for empirical_pm_recovery; do not alter science files.

Keeps the existing stage-1 and stage-2 source hashes, so existing work_*/patches
and site results can be reused with the same arguments. Never run concurrently
with the original process against the same output directory.
"""
from pathlib import Path
from urllib.parse import quote
import shutil
import subprocess
import time

from . import empirical_pm_recovery as stage2
from . import local_pm_sensitivity as p1


def obtain_resumable(r, local, cache, download, reserve_gb):
    name = r["filename"]
    if name in local and local[name].is_file():
        return local[name], False
    target = cache / name
    if target.is_file():
        return target, True
    if not download:
        raise FileNotFoundError("Not local; rerun with --download: " + name)
    part = target.with_suffix(".part")
    url = "https://mast.stsci.edu/api/v0.1/Download/file/?uri=" + quote(
        "mast:JWST/product/" + name, safe=":/")
    last = ""
    for attempt in range(1, 7):
        if shutil.disk_usage(cache).free < reserve_gb * 1024**3:
            raise RuntimeError("Scratch free space below reserve; partial retained")
        size = part.stat().st_size if part.exists() else 0
        print(f"DOWNLOAD {name} attempt {attempt}/6 from {size} bytes",
              flush=True)
        command = ["curl", "--fail", "--location", "--connect-timeout", "45",
                   "--max-time", "14400", "--speed-limit", "1024",
                   "--speed-time", "180", "--silent", "--show-error",
                   "--write-out", "%{http_code}", "--output", str(part)]
        if size:
            command += ["--continue-at", "-"]
        proc = subprocess.run(command + [url], stdout=subprocess.PIPE, text=True)
        http = proc.stdout.strip()
        if proc.returncode == 0:
            if not part.is_file() or part.stat().st_size < 1024**2:
                raise RuntimeError("Suspiciously small MAST product; partial retained")
            if part.stat().st_size % 2880 != 0:
                raise RuntimeError("Unexpected uncompressed FITS size; partial retained")
            with part.open("rb") as f:
                if not f.read(9).startswith(b"SIMPLE  ="):
                    raise RuntimeError("Download is not an uncompressed FITS file")
            part.replace(target)
            print(f"DOWNLOAD COMPLETE {name}: {target.stat().st_size} bytes",
                  flush=True)
            return target, True
        last = f"curl={proc.returncode}, HTTP={http}"
        print(f"DOWNLOAD RETRY {name}: {last}", flush=True)
        # Resume rejected: retry from zero, without touching original FITS.
        if size and (proc.returncode in (33, 36) or http == "416"):
            print("Server rejected Range resume; restarting this file only", flush=True)
            part.unlink(missing_ok=True)
        if attempt < 6:
            time.sleep(min(60, 5 * 2**(attempt - 1)))
    raise RuntimeError(f"MAST download failed after six attempts ({last}); partial retained: {part}")


def main():
    # No change to either scientific module on disk (hashes remain unchanged).
    p1.obtain = obtain_resumable
    stage2.main()


if __name__ == "__main__":
    main()
