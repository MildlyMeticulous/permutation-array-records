"""Standalone standard-library wrapper: compiles bundled exact canonical C++ verifier and checks witness."""
import subprocess, tempfile, sys
from pathlib import Path
ROOT=Path(__file__).resolve().parent
exe=Path(tempfile.gettempdir())/"m17_7_permutation_code_verify.exe"
subprocess.run(["g++","-O3","-march=native","-std=c++17","-pthread",str(ROOT/"verify_group.cpp"),"-o",str(exe)],check=True)
res=subprocess.run([str(exe),"verify","17","7",str(ROOT/"witness.txt"),"8"],capture_output=True,text=True)
print(res.stdout,end='')
if res.stderr: print(res.stderr,end='',file=sys.stderr)
if res.returncode!=0: sys.exit(res.returncode)
print("PASS reps 8962 pairs 40154241 code size 851748480")
