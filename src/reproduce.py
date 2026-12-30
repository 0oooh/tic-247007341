"""Run the five-sector TESS and ZTF analysis, keeping downloads outside version control."""

import argparse
import csv
import hashlib
import subprocess
import sys
import requests
from common import ROOT, D


def validate(file, row):
    if (
        file.stat().st_size != int(row["bytes"])
        or hashlib.sha256(file.read_bytes()).hexdigest() != row["sha256"]
    ):
        raise ValueError(
            f"{file.name}: input differs from the archived digest. Check the release and query before updating the sample."
        )


def access(row, fetch):
    file = D / row["name"]
    if file.parent != D or not row["url"].startswith(
        (
            "https://stpubdata.s3.us-east-1.amazonaws.com/",
            "https://irsa.ipac.caltech.edu/",
        )
    ):
        raise ValueError("Unexpected product location")
    if not file.exists():
        if not fetch:
            raise FileNotFoundError(
                "Run python src/reproduce.py --fetch or place the original data in .cache/"
            )
        print("Fetching", file.name, flush=True)
        temp = file.with_suffix(".part")
        with requests.get(row["url"], stream=True, timeout=(20, 120)) as response:
            response.raise_for_status()
            with temp.open("wb") as out:
                for block in response.iter_content(1024 * 256):
                    out.write(block)
        validate(temp, row)
        temp.replace(file)
    validate(file, row)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--fetch", action="store_true", help="Download missing inputs (about 223 MB)"
    )
    args = parser.parse_args()
    with (ROOT / "inputs/products.csv").open() as src:
        for row in csv.DictReader(src):
            access(row, args.fetch)
    for name in (
        "locate247",
        "eclipse247",
        "secondary247",
        "ephemeris",
        "plots",
        "timing",
        "verify",
    ):
        subprocess.run(
            [sys.executable, "-B", str(ROOT / "src" / (name + ".py"))], check=True
        )
