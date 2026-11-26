"""Download and checksum the three public references used by prepare.py."""
import hashlib
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory
from urllib.request import urlopen

DATA = Path(__file__).resolve().parents[1] / "data"
FILES = {
    "hg19.2bit": (
        "https://hgdownload.soe.ucsc.edu/goldenPath/hg19/bigZips/hg19.2bit",
        "797bdb4391cbe23bd30268d41d0d86676fd7b36b7f8e76797b1882d585766fa3",
    ),
    "annotation.txt.gz": (
        "https://hgdownload.soe.ucsc.edu/goldenPath/hg19/database/wgEncodeGencodeBasicV28lift37.txt.gz",
        "2a308bac30a0a369036645772df46a8c713e6955d1dae90ae00f4ca6e2c5f25f",
    ),
    "supp.xlsx": (
        "https://pmc-oa-opendata.s3.amazonaws.com/PMC11399106.1/41592_2024_2335_MOESM4_ESM.xlsx",
        "1989569327a074db586f91e47769ba805f4439b43f57de8a988f60ac8e726b1e",
    ),
}


def verify(path, expected):
    with path.open("rb") as stream:
        actual = hashlib.file_digest(stream, "sha256").hexdigest()
    if actual != expected:
        raise ValueError(f"SHA-256 mismatch for {path.name}: {actual}")


def main():
    DATA.mkdir(exist_ok=True)
    for name, (url, checksum) in FILES.items():
        target = DATA / name
        if target.exists():
            verify(target, checksum)
        else:
            with TemporaryDirectory(dir=DATA) as tmp:
                download = Path(tmp) / name
                with urlopen(url, timeout=180) as response, download.open("wb") as out:
                    shutil.copyfileobj(response, out)
                verify(download, checksum)
                download.replace(target)
        print(f"Verified {name}")


if __name__ == "__main__":
    main()
