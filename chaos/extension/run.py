"""Replay the pilot on another fixed set of fields, in separate processes."""
import sys

from select_hosts import HERE, CACHE
import collect
import inject
import pairs
import survey


def fixed_inputs():
    paths = ("protocol.md", "run.py", "select_hosts.py", "schedule.csv", "archive.csv",
             "manifest.csv", "forecasts.csv", "discovery.csv", "../protocol.md",
             "../quantization.md", "../pairs.py", "../collect.py", "../archive.py",
             "../survey.py", "../inject.py")
    return {p: survey.digest(HERE / p) for p in paths}


def quantized(power):
    return {"quantized": pairs.envelopes(power)["quantized"]}


# Restrict all writes to this directory, including in spawned archive workers.
for module in (collect, survey, inject):
    module.HERE = HERE
    module.CACHE = CACHE
survey.MODES = ("quantized",)
survey.envelopes = quantized
survey.fixed_inputs = fixed_inputs
inject.CONDITIONS = [("tent", 1.)]


if __name__ == "__main__":
    if sys.argv[1:] == ["fetch"]:
        collect.main()
    elif sys.argv[1:] == ["discover"]:
        survey.run(True)
    elif sys.argv[1:] == ["validate"]:
        survey.run(False)
    elif sys.argv[1:] == ["inject"]:
        inject.run()
    else:
        raise SystemExit("Run fetch, discover, validate, then inject.")
