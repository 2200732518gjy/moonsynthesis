"""Enforce the exact MoonBit toolchain used by CI and documented releases."""
import re
import shutil
import subprocess

EXPECTED = {
    "moonc": ("moonc", "-v", r"v1\.0\.0-rc3\+59b6157b9(?=\s|$)"),
    "moon": ("moon", "version", r"moon 0\.1\.20261218\b"),
    "moonrun": ("moonrun", "--version", r"moonrun 0\.1\.20261218\b"),
}

for name, (executable, argument, pattern) in EXPECTED.items():
    result = subprocess.run(
        [executable, argument], capture_output=True, text=True, check=True
    )
    output = (result.stdout + result.stderr).strip()
    print(shutil.which(executable), output)
    if re.search(pattern, output) is None:
        raise SystemExit(f"{name} does not match the required toolchain: {pattern}")
