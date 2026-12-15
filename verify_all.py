"""Master SHA-256 and verifier runner for permutation-array-records."""
import argparse
import hashlib
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
HEAVY = {
    "m15_5_permutation_code",
    "m16_6_permutation_code",
    "m17_7_permutation_code",
    "m17_8_permutation_code",
}


def check_sha256():
    lines = [
        line.strip()
        for line in (ROOT / "SHA256SUMS.txt").read_text(encoding="utf-8").splitlines()
        if line.strip()
    ]
    for line in lines:
        expected, rel = line.split(None, 1)
        p = ROOT / rel
        actual = hashlib.sha256(p.read_bytes()).hexdigest()
        if actual != expected:
            raise AssertionError(f"SHA-256 mismatch for {rel}: {actual} != {expected}")
    print(f"SHA256SUMS OK ({len(lines)} witnesses verified)")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--quick", action="store_true", help="Skip the 4 largest multi-minute records")
    parser.add_argument("--all", action="store_true", help="Run all 19 verifiers")
    args = parser.parse_args()

    check_sha256()
    if not args.quick and not args.all:
        print("Pass --quick or --all to execute the standalone verifiers.")
        return

    for rdir in sorted((ROOT / "records").iterdir()):
        if not rdir.is_dir():
            continue
        if args.quick and rdir.name in HEAVY:
            print(f"SKIP (heavy): {rdir.name}")
            continue
        print(f"=== Verifying {rdir.name} ===", flush=True)
        res = subprocess.run([sys.executable, str(rdir / "verify.py")], cwd=rdir)
        if res.returncode != 0:
            sys.exit(res.returncode)
    print("ALL SELECTED VERIFIERS PASSED")


if __name__ == "__main__":
    main()
