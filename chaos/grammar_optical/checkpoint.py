"""Freeze B decisions and a specific prediction before releasing C."""
from records import lock
from model import HERE

FILES = ["nearby_lock.json", "revision_lock.json", "nearby_B.csv", "nearby_weak_B.csv",
         "nearby_B_controls.csv", "../grammar_visits/B.csv", "beta_plan.md", "retest.py"]

if __name__ == "__main__":
    for name in ("nearby_lock.json", "revision_lock.json"):
        lock(HERE/name)
    lock(HERE/"confirm_lock.json", FILES)
