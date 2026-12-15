"""Use the local archive reader before loading the sibling numerical comparison helper."""
from pathlib import Path
import sys
import retrieve
import reconstruct

assert Path(retrieve.__file__).resolve().parent == reconstruct.HERE
sys.path.append(str(reconstruct.HERE.parent/"chime_grid"))


if __name__=="__main__":
    reconstruct.run("--create" in sys.argv)
