"""Receipt: .vhdr header unit V vs channels.tsv n/a, and what the release states about the unit (nm000577).

Usage: python 2026-10-29_vhdr-units-na.py <nm000577 root> <nm000577 git clone>

<nm000577 root> holds origin/main with the annexed .vhdr/.eeg and sourcedata/zenodo-22805379/data.zip fetched,
<nm000577 git clone> has origin/main and the PR branch checked out.
"""

import csv
import hashlib
import io
import re
import subprocess
import sys
import zipfile
from pathlib import Path

import mne
import numpy as np

REF = "origin/main"
SRC = "sourcedata/zenodo-22805379"
UNIT_TEXT = re.compile(r"\b(µV|uV|mV|nV|volts?|voltages?|microvolts?|millivolts?)\b|[\"'(](µV|uV|mV|nV|V)[\"')]", re.IGNORECASE)
ANNEX_KEY = re.compile(rb"annex/objects/(?:\S*/)?SHA256E-s\d+--([0-9a-f]{64})")
YLABEL = re.compile(r"set_ylabel\((f?[\"'][^\"']*[\"'])")


def digest(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        while chunk := f.read(1 << 24):
            h.update(chunk)
    return h.hexdigest()


def git(clone: Path, *args: str) -> bytes:
    out = subprocess.run(["git", "-C", clone, *args], capture_output=True)
    assert out.returncode == 0, out.stderr.decode()
    return out.stdout


def same_as_main(root: Path, clone: Path, rel: str) -> bool:
    """File equals origin/main: sha256 = git-annex key, or bytes = git blob."""
    blob = git(clone, "show", f"{REF}:{rel}")
    key = ANNEX_KEY.search(blob) if len(blob) < 1024 else None  # symlink target or pointer file
    if key is not None:
        return key[1].decode() == digest(root / rel)
    return blob == (root / rel).read_bytes()


def tsv(text: str) -> list[dict[str, str]]:
    return list(csv.DictReader(io.StringIO(text), delimiter="\t"))


def header_channels(path: Path) -> list[list[str]]:
    rows, section = [], None
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.startswith("["):
            section = line.strip()
        elif section == "[Channel Infos]" and re.match(r"Ch\d+=", line):
            rows.append(line.split("=", 1)[1].split(","))
    return rows


def main() -> None:
    root, clone = map(Path, sys.argv[1:3])
    print(f"origin/main {git(clone, 'rev-parse', REF).decode().strip()}, "
          f"PR head {git(clone, 'rev-parse', 'HEAD').decode().strip()}\n")
    manifest = {r["path"]: r for r in tsv(git(clone, "show", f"{REF}:{SRC}/DEIDENTIFICATION_MANIFEST.tsv").decode())}
    zip_rel = f"{SRC}/data.zip"
    zip_sha = digest(root / zip_rel)
    print(f"data.zip sha256 {zip_sha}: == git-annex key at main {same_as_main(root, clone, zip_rel)}, "
          f"== manifest sha256_original {zip_sha == manifest['data.zip']['sha256_original']}\n")
    archive = zipfile.ZipFile(root / zip_rel)

    cols = ["recording", "release CSV", "CSV header", "samples", ".vhdr channel (name, resolution, unit)",
            "channels.tsv units main", "channels.tsv head == main", "vhdr+eeg+tsv == main", "float32(CSV) == stored",
            "MNE unit", "MNE get_data / stored"]
    print("| " + " | ".join(cols) + " |")
    print("|---" * len(cols) + "|")
    vhdrs = sorted(root.glob("sub-*/ieeg/*_ieeg.vhdr"))
    units = []
    for vhdr in vhdrs:
        stem = str(vhdr.relative_to(root)).removesuffix("_ieeg.vhdr")
        m = re.fullmatch(r"sub-p(\d+)/ieeg/sub-p\d+_task-stim_acq-(\w+)_run-(\d+)", stem)
        member = f"{m[2]}/p{int(m[1])}_s{int(m[3])}_{m[2]}.csv"
        lines = archive.read(member).decode().split()
        values = np.array(lines[1:], dtype=np.float64)
        stored = np.fromfile(root / f"{stem}_ieeg.eeg", dtype="<f4")
        chans = header_channels(vhdr)
        units += [c[3] for c in chans]
        tsv_main = git(clone, "show", f"{REF}:{stem}_channels.tsv")
        raw = mne.io.read_raw_brainvision(vhdr, preload=True, verbose="error")
        nonzero = stored != 0
        ratio = sorted({float(f"{r:.6g}") for r in raw.get_data()[0][nonzero] / stored[nonzero]})
        row = [Path(stem).name, member, lines[0], len(values), "; ".join(",".join([c[0], c[2], c[3]]) for c in chans),
               ", ".join(sorted({r["units"] for r in tsv(tsv_main.decode())})),
               git(clone, "show", f"HEAD:{stem}_channels.tsv") == tsv_main,
               all(same_as_main(root, clone, f"{stem}{s}") for s in ("_ieeg.vhdr", "_ieeg.eeg", "_channels.tsv")),
               values.astype(np.float32).tobytes() == stored.tobytes(),
               repr(raw.info["chs"][0]["unit"]),
               ", ".join(map(str, ratio))]
        print("| " + " | ".join(map(str, row)) + " |", flush=True)
    print(f"\n{len(vhdrs)} headers, {len(units)} channel records, header units: "
          + ", ".join(f"{u} ({units.count(u)})" for u in sorted(set(units))))
    print(f"CSV members in data.zip: {sum(i.filename.endswith('.csv') for i in archive.infolist())}\n")

    print("Authors' scripts in sourcedata (unit-like text and amplitude axis labels):\n")
    print("| file | == main | sha256 == manifest | unit-like text (line: match) | set_ylabel strings |")
    print("|---|---|---|---|---|")
    for script in sorted((root / SRC).glob("*.py")):
        rel = f"{SRC}/{script.name}"
        hits = [f"{n}: {m.group(0)}" for n, line in enumerate(script.read_text().splitlines(), 1)
                for m in UNIT_TEXT.finditer(line)]
        labels = sorted(set(YLABEL.findall(script.read_text())))
        print(f"| {script.name} | {same_as_main(root, clone, rel)} | "
              f"{digest(script) == manifest[script.name]['sha256_original']} | {'; '.join(hits) or 'none'} | "
              f"{', '.join(labels) or 'none'} |")
    print(f"\nPython {sys.version.split()[0]}, MNE {mne.__version__}, numpy {np.__version__}")


if __name__ == "__main__":
    main()
