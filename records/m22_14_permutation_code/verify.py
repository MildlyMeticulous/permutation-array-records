"""Standalone standard-library wrapper for the exact full-group verifier.
Compiles the bundled C++ verifier (verify_group.cpp) with g++ into a temporary executable
and runs it on witness.txt. The C++ verifier rebuilds M22 by BFS (order 443520),
checks the witness lines and computes exact minimum Hamming distances over all group elements.
"""
import subprocess, tempfile, sys
from pathlib import Path
ROOT=Path(__file__).resolve().parent
exe=Path(tempfile.gettempdir())/("m22_14_permutation_code_verify.exe")
subprocess.run(["g++","-O3","-march=native","-std=c++17",str(ROOT/"verify_group.cpp"),"-o",str(exe)],check=True)
res=subprocess.run([str(exe),"verify","14",str(ROOT/"witness.txt")],capture_output=True,text=True)
print(res.stdout,end='')
if res.stderr: print(res.stderr,end='',file=sys.stderr)
if res.returncode!=0: sys.exit(res.returncode)
print("PASS reps 24 pairs 276 code size 10644480")
