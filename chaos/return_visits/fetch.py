"""Use the earlier three-stage SPOC downloader with this sample and its own locks."""
import sys

from select_flares import ECHO, EXCLUDED, HERE, SCR, check

sys.dont_write_bytecode = True
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE.parent / "grammar_visits"))
from grammar_visits import fetch as loader

loader.HERE = HERE
loader.SCR = SCR
loader.INPUTS = ("plan.md", "select_flares.py", "fetch.py", "sources.json", "selection.csv",
                 "patterns.csv", "catalogue.csv.gz", "pointings.csv.gz", "../grammar_visits/fetch.py",
                 "../grammar_visits/select_hosts.py", "../../sync/source_hashes.json",
                 "../../sync/spans.csv", "../../sync/metadata.py", "../../sync/archive.py",
                 *EXCLUDED, *ECHO)
CHECKPOINT = "../return_optical/confirm_lock.json"


if __name__ == "__main__":
    args = sys.argv[1:]
    plan = check()
    if args == ["freeze"]:
        loader.freeze()
    elif args == ["reserve"]:
        loader.freeze(CHECKPOINT)
    elif args in (["A"], ["B"], ["A", "B"], ["C"]):
        for stage in args:
            loader.acquire(stage, plan)
    else:
        raise SystemExit("Replay with fetch.py A B, then fetch.py C")
