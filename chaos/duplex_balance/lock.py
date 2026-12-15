"""Pin a local protocol and implementation before comparisons."""
import hashlib
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
SHA = "8aaa542afeb52f2797fe19c063a7f9403c23ce924d8134fc453e26b3765bd558"
URL = "https://burjcdigital.urjc.es/server/api/core/bitstreams/65e8d739-543f-44de-883b-ad5d55a648e3/content"


def pin(name, names, create=False):
    manifest = {"manuscript_sha256": SHA}
    for path in names:
        b = (HERE / path).read_bytes().replace(b"\r\n", b"\n")
        manifest[path] = hashlib.sha256(b).hexdigest()
    f = HERE / (name + ".json")
    if create and not f.exists():
        f.write_bytes((json.dumps(manifest, indent=2, sort_keys=True) + "\n").encode())
    if manifest != json.loads(f.read_text()):
        raise ValueError(f"{name} checksum mismatch")


def plan(create=False):
    pin("plan", ["protocol.md", "lock.py"], create)


def implementation(create=False):
    plan()
    pin("implementation", ["plan.json", "extract.py", "balance.py", "study.py"], create)


if __name__ == "__main__":
    plan("--plan" in sys.argv)
    if "--code" in sys.argv:
        implementation(True)
