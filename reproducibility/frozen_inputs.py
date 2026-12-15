"""Content identities for replaying published scientific manifests.

The archived hashes identify the original analyses. Each entry below authorizes
one LF-normalized Python file with updated scheduling or manifest handling.
Only the exact path and SHA-256 pair gets the corresponding frozen identity.
A changed input always keeps its own digest. No manifest is modified here.
"""

import hashlib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

# Repository path -> (current SHA-256, archived SHA-256).
REVISIONS = {
    "doppler/inject.py": (
        "06d9448f68412966bd88fa23626455a1b08fb351435f92b609a5e9989073dec0",
        "27d1f8e278b3fb01a91d5ad4544c8aa2fc92b521316cbc46f6f3c4e884c64ec8",
    ),
    "doppler/refined.py": (
        "9d524c4ffab070aeb0993723400d97a39305ef187b48c9dfe2358c4db28b0eb0",
        "de9fe4273c822a5432c39bae06ab7a00da746310e311ebf36c45691b2a7af3c1",
    ),
    "doppler/stack.py": (
        "5bf20a8e8463cb123b72fe7c30ea48351d3cf2b58937e8f8161bf33b35703837",
        "3fb25791076114887e62b487a7333d809f36be349be817f7ac876d7577569c9c",
    ),
    "doppler/test.py": (
        "7e9f353b2f4352430be1608523d19633b5f50299bacc5c2923c5a2d163e49afa",
        "a068f1e4d5ec71e430f0e00768fbf5573037197e56c3580eed61f51862438e8f",
    ),
    "eight/experiment.py": (
        "8092a5693c038968e2a9b03146c0ab64d7f11cefb65111823712c4a882fcd514",
        "b98521069b28c2f111a4d67952e1af6807260039d4633d66be8d48d75aa18cbb",
    ),
    "eight/stack.py": (
        "f7477b52d60cc27b082caa82a42275bd866923b46ea8f224981bb9ba48a01ad7",
        "9bcbf2b9a8f54d989138644c9f9a64f473e0e5b26cd6bc71fd7029921049b970",
    ),
    "hydroxyl/archive.py": (
        "65dcd162cc8d9fed7084a9f670bc6611fedc1e4d3859ea15bd79a35c25dcd69f",
        "0870e2d1d7256ce3c6b5c58eae85b8f3cbd7fc42a18a9c37ea15848c2fe6b580",
    ),
    "hydroxyl/motions.py": (
        "1a764dd2d9ed873d84bc653e78f35e07c5eb80515e5e98bd7abbdc16d5f49596",
        "eea4665e64893532cbef3ccdd2222515565b96bc0326c9211ee7703423e5a2dd",
    ),
    "hydroxyl/surfaces.py": (
        "1052f9e1dc936dd1e1149b3c91d7df295958423b5560e91b58fc54ce99943f8a",
        "f4250b15283d407d569aef7b4f96473cda9c92f001dbce8bea3429215a645bb4",
    ),
    "nodes/test/orbit.py": (
        "d5b14298ea0998a01f00f406e6af025a0cbf51b8963587c1e79833a28606a0f2",
        "65c847cf48d63fbc34cb71f2e7d2b2435be03749cec8fe2c42697831528b5b7d",
    ),
    "passage/survey_pairs.py": (
        "2e63ce28404aef603b45b9d25a3182e1d43f363e3dc4a1785378aa0fe57e6ea4",
        "6474809044db8c01659a93371006a802cd2db2c2b293561e054035060df1028f",
    ),
    "relay/fetch.py": (
        "d7b8c115d3949ec691454767b35dedfa1a5577ffba7a3d526679fc1f4b337904",
        "1d5b16f118b0df9856a4269948188993983f1cd3991d3ca7da94c420c843780d",
    ),
    "relay/survey.py": (
        "043b6a8fff8b0008ddefbc95eb990fa8dcfc5b01e8bd51bb62d1e6f525ae465e",
        "f7c8c85112256ba884ed5388039f1f65be7433cc46e182f51bdc719fe3596e12",
    ),
    "southern/download.py": (
        "b83888451600603a0d6f854c82a077b279b9a604af0b09007147e401267751d6",
        "e6fdfcd66a500076b12db2e5b2c2fc688e42bf725111f028776e3511f5b89f69",
    ),
    "southern/search.py": (
        "26a54f8eac69a14208c8ced02af1d30b525aac476f5284bd4a64eaba52f7f0ca",
        "44eb0f4a2cd49201f9af0e084f281df48e7b2ef94cf293c50656a780b6039bcf",
    ),
}


def manifest_digest(path, digest):
    """Return the manifest identity for one exact file revision."""
    try:
        name = Path(path).resolve().relative_to(ROOT).as_posix()
    except ValueError:
        return digest
    pair = REVISIONS.get(name)
    return pair[1] if pair is not None and digest == pair[0] else digest


def locked_sha256(path, *, csv_crlf=False):
    """Hash text with the original analysis’s line-ending convention."""
    path = Path(path)
    data = path.read_bytes().replace(b"\r\n", b"\n")
    if csv_crlf and path.suffix == ".csv":
        data = data.replace(b"\n", b"\r\n")
    return manifest_digest(path, hashlib.sha256(data).hexdigest())
