"""Check the distribution and rerun the finite computations. Python 3.10+."""
import hashlib
from pathlib import Path
import subprocess
import sys


ROOT = Path(__file__).resolve().parent
FILES = {"CITATION.cff", "LICENSE", "README.md", "constructions.py",
         "llms.txt", "paper.pdf", "paper.tex", "ququart65.csv",
         "sections.py", "verify.py"}


def check():
    expected = FILES.copy()
    for line in (ROOT / "SHA256SUMS").read_text(encoding="ascii").splitlines():
        digest, name = line.split("  ")
        if name not in expected:
            raise SystemExit("Unexpected or duplicate manifest entry: " + name)
        expected.remove(name)
        if hashlib.sha256((ROOT / name).read_bytes()).hexdigest() != digest:
            raise SystemExit("Checksum mismatch: " + name)
    if expected:
        raise SystemExit("Missing from SHA256SUMS: " + ", ".join(sorted(expected)))
    print("Verified package digests.", flush=True)


def main():
    if sys.version_info < (3, 10) or not __debug__:
        raise SystemExit("Python 3.10+ with assertions enabled is required.")
    if len(sys.argv) != 1:
        raise SystemExit("Usage: python3 verify.py")
    check()
    for script in ("sections.py", "constructions.py"):
        subprocess.run([sys.executable, "-I", "-B", str(ROOT / script)],
                       check=True, cwd=ROOT)
    print("All finite checks completed.")


if __name__ == "__main__":
    main()
