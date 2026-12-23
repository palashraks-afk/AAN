"""Put the backed-up AAN results back after the big data folders were deleted.

    python scripts/restore_backup.py                      # restores into D:/AAN_data/derived
    python scripts/restore_backup.py --dest /some/folder  # or anywhere else

It joins backup_data/AAN_results_backup.zip.part*, checks every part and the whole zip against MANIFEST.json,
and unpacks the zip. What it restores is listed in backup_data/CONTENTS.txt. The large inputs (DecodeME, the
comparison GWAS, the atlas, the 1000 Genomes reference) are not in the backup; docs/16_storage_and_restore.md
says how to download them again.
"""
import argparse
import hashlib
import json
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
BACKUP = ROOT / "backup_data"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dest", default="D:/AAN_data/derived")
    args = ap.parse_args()
    manifest = json.loads((BACKUP / "MANIFEST.json").read_text(encoding="utf-8"))

    data = bytearray()
    for part in manifest["parts"]:
        chunk = (BACKUP / part["name"]).read_bytes()
        if hashlib.md5(chunk).hexdigest() != part["md5"]:
            raise SystemExit(f"{part['name']} is damaged or incomplete (checksum differs)")
        data += chunk
    if hashlib.md5(bytes(data)).hexdigest() != manifest["zip_md5"]:
        raise SystemExit("the joined zip does not match its checksum")

    dest = Path(args.dest)
    dest.mkdir(parents=True, exist_ok=True)
    tmp = dest / "_restore.zip"
    tmp.write_bytes(bytes(data))
    with zipfile.ZipFile(tmp) as z:
        z.extractall(dest)
    tmp.unlink()
    print(f"restored {manifest['n_files']} files into {dest}")


if __name__ == "__main__":
    main()
