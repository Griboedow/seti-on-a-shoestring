"""Acquire W1 on exactly the same field as the prior W2 test."""
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent/'floor'))
from retrieve import run

if __name__=='__main__': run(1,ROOT)
