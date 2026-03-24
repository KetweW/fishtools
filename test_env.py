import warnings
warnings.filterwarnings("ignore")

from fishtools.mkprobes.candidates import get_candidates
from fishtools.mkprobes.screen import run_screen
from fishtools.mkprobes.codebook.finalconstruct import construct
from fishtools.mkprobes.ext.dataset import Dataset
print("ALL FISHTOOLS IMPORTS OK")

import subprocess
r = subprocess.run(["bowtie2", "--version"], capture_output=True)
print("BOWTIE2:", "OK" if r.returncode == 0 else "FAIL")

r = subprocess.run(["jellyfish", "--version"], capture_output=True)
print("JELLYFISH:", "OK" if r.returncode == 0 else "FAIL")
