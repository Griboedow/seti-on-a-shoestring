"""Read-only check that a local research revision reached main and GitHub Pages."""
import argparse
from pathlib import Path
import subprocess
import sys
import requests

ROOT = Path(__file__).resolve().parents[1]
NAME = "seti-on-a-shoestring"
SOURCE = f"https://github.com/Griboedow/{NAME}.git"
SITE = "https://griboedow.github.io"


def git(*args):
    return subprocess.check_output(["git", *args], cwd=ROOT, text=True).strip()


def check(paths):
    revision = git("rev-parse", "HEAD")
    main = git("ls-remote", "--exit-code", SOURCE, "refs/heads/main").split()[0]
    if revision != main:
        # A newer published revision is fine if it contains this work.
        if subprocess.run(["git","merge-base","--is-ancestor",revision,main],
                          cwd=ROOT, capture_output=True).returncode:
            raise ValueError(f"Cannot confirm HEAD {revision} on main {main}. Fetch and check ancestry.")
    response = requests.get(SITE+"/publication.json",timeout=30)
    response.raise_for_status()
    published = response.json()["sources"][NAME]
    if published != main:
        raise ValueError(f"Published {published}, GitHub main {main}. Check the publisher run.")
    print(f"HEAD {revision} is included in published main {main}")
    for path in paths:
        article = (ROOT/path).resolve().relative_to(ROOT)
        if article.suffix != ".md":
            raise ValueError(f"Expected a Markdown path, got {path}")
        route = "" if article == Path("README.md") else article.with_suffix(".html").as_posix()
        url = f"{SITE}/research/{NAME}/{route}"
        page = requests.get(url,timeout=30)
        page.raise_for_status()
        if f"/{NAME}/blob/{published}/{article.as_posix()}" not in page.text:
            raise ValueError(f"Missing source revision on {url}")
        print(url)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("paths", nargs="*", default=["README.md"],
                     help="Repository-relative Markdown paths to verify on the site")
    try:
        check(cli.parse_args().paths)
    except (ValueError, KeyError, subprocess.CalledProcessError, requests.RequestException) as exc:
        sys.exit(str(exc))
