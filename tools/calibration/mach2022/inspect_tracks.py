"""Fetch the deposited trajectories of Mach et al. 2022 and list what the archive holds.

    python tools/calibration/mach2022/inspect_tracks.py --zip FOLDER/Mach_et_al_NG_2022.zip --download

The deposit (doi:10.5281/zenodo.6627715, one zip of 139 MB) is not in the repository and was not
inspected when the fit was written. This script is the first step of analysing it with the
estimator used on the simulation: it downloads the file if asked (size and MD5 checked against
the record), then prints which kinds of file the archive holds and the first lines of a few of
each kind, without unpacking anything to disk. The analysis is written for the format found.

Nothing is fitted here and no number from this script is a result. Standard library only. Keep the
zip outside the repository (a folder under the key ``runs_dir`` of ``local_paths.yaml``).
"""
import argparse
import hashlib
import io
import json
import os
import re
import sys
import urllib.request
import zipfile
from collections import defaultdict

RECORD = "https://zenodo.org/api/records/6627715"
TEXT = {".csv", ".tsv", ".txt", ".json", ".md", ".py", ".yaml", ".yml", ".tab", ".dat", ".xml", ".ijm", ".r", ".sh", ""}


def download(path):
    """The record's file with the zip's name, checked against the record's size and MD5."""
    with urllib.request.urlopen(RECORD, timeout=60) as handle:
        record = json.load(handle)
    wanted = os.path.basename(path)
    entries = [f for f in record["files"] if f["key"] == wanted]
    if not entries:
        raise SystemExit(f"the record lists {[f['key'] for f in record['files']]}, not {wanted}")
    entry = entries[0]
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    digest, done, part = hashlib.md5(), 0, path + ".part"
    with urllib.request.urlopen(entry["links"]["self"], timeout=120) as source, open(part, "wb") as target:
        while True:
            block = source.read(1 << 20)
            if not block:
                break
            target.write(block)
            digest.update(block)
            done += len(block)
    expected = str(entry.get("checksum", "")).replace("md5:", "")
    if done != int(entry["size"]) or (expected and digest.hexdigest() != expected):
        raise SystemExit(f"download does not match the record: {done} bytes, md5 {digest.hexdigest()}; expected {entry['size']}, {expected}")
    os.replace(part, path)
    print(f"downloaded {wanted}: {done:,} bytes, MD5 matches the record")


def kind_of(name):
    """Folders and file names with their numbers replaced, so that one line stands for all cells or dates."""
    folder, _, base = name.rpartition("/")
    stem, extension = os.path.splitext(base)
    return re.sub(r"\d+", "#", folder), extension.lower(), re.sub(r"\d+", "#", stem)


def first_lines(raw, lines, width=240):
    text = raw.decode("utf-8", errors="replace")
    return [line[:width] for line in text.splitlines()[:lines]]


def describe(archive, lines, samples, depth=0):
    """Groups of files of one kind, with the first lines of a few members."""
    groups = defaultdict(list)
    for info in archive.infolist():
        if not info.is_dir():
            groups[kind_of(info.filename)[:2]].append(info)
    out = []
    for (folder, extension), members in sorted(groups.items()):
        members.sort(key=lambda info: info.filename)
        group = {"folder": folder, "extension": extension, "files": len(members), "bytes": int(sum(i.file_size for i in members)),
                 "name_patterns": sorted({kind_of(i.filename)[2] for i in members})[:12],
                 "smallest_bytes": int(min(i.file_size for i in members)), "largest_bytes": int(max(i.file_size for i in members)),
                 "examples": []}
        picks = [members[0], members[len(members) // 2], members[-1]][:samples] if len(members) > 2 else members[:samples]
        for info in dict.fromkeys(picks):
            example = {"name": info.filename, "bytes": int(info.file_size)}
            if extension in TEXT and info.file_size <= 200 << 20:
                raw = archive.read(info)
                example["lines"] = raw.count(b"\n")
                example["first_lines"] = first_lines(raw, lines)
            elif extension == ".zip" and depth == 0 and info.file_size <= 1 << 30:
                with zipfile.ZipFile(io.BytesIO(archive.read(info))) as inner:
                    example["inside"] = describe(inner, lines, 1, depth=1)
            group["examples"].append(example)
        out.append(group)
    return out


def show(groups, indent=""):
    for group in groups:
        print(f"{indent}{group['folder'] or '.'}/*{group['extension'] or ' (no extension)'}: {group['files']} files, {group['bytes']:,} bytes "
              f"({group['smallest_bytes']:,} to {group['largest_bytes']:,}); names like {', '.join(group['name_patterns'][:4])}")
        for example in group["examples"]:
            print(f"{indent}  {example['name']} ({example['bytes']:,} bytes" + (f", {example['lines']:,} lines)" if "lines" in example else ")"))
            for line in example.get("first_lines", []):
                print(f"{indent}    | {line}")
            if "inside" in example:
                show(example["inside"], indent + "      ")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--zip", required=True, help="path of Mach_et_al_NG_2022.zip (outside the repository)")
    parser.add_argument("--download", action="store_true", help="fetch the file from Zenodo if it is not there (139 MB)")
    parser.add_argument("--lines", type=int, default=6, help="first lines shown of each example file")
    parser.add_argument("--samples", type=int, default=2, help="example files shown of each kind")
    parser.add_argument("--out", default=None, help="listing as JSON (default: tracks-listing.json beside the zip)")
    args = parser.parse_args(argv)
    if hasattr(sys.stdout, "reconfigure"):                 # a Windows console cannot print every byte of the archive's files
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    if not os.path.exists(args.zip):
        if not args.download:
            raise SystemExit(f"{args.zip} is not there; pass --download to fetch it from {RECORD}")
        download(args.zip)
    with zipfile.ZipFile(args.zip) as archive:
        infos = [i for i in archive.infolist() if not i.is_dir()]
        groups = describe(archive, args.lines, args.samples)
    report = {"what": "contents of the trajectory deposit of Mach et al. 2022 (doi:10.5281/zenodo.6627715); a listing, not a result",
              "zip_bytes": os.path.getsize(args.zip), "files": len(infos), "unpacked_bytes": int(sum(i.file_size for i in infos)), "groups": groups}
    out = args.out or os.path.join(os.path.dirname(os.path.abspath(args.zip)), "tracks-listing.json")
    with open(out, "w", encoding="utf-8") as handle:
        json.dump(report, handle, indent=1)
    print(f"{os.path.basename(args.zip)}: {report['zip_bytes']:,} bytes, {report['files']} files, {report['unpacked_bytes']:,} bytes unpacked, {len(groups)} kinds")
    show(groups)
    print(out)
    return report


if __name__ == "__main__":
    main()
