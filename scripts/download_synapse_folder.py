"""Download a Synapse folder (e.g., an AACR Project GENIE release) to the local data folder and write a checksum manifest.

Your Synapse personal access token is read by synapseclient from the SYNAPSE_AUTH_TOKEN environment variable or
from ~/.synapseConfig. It is never passed on the command line or stored in this repository.

Usage (inside the project's virtual environment, after `pip install -e "python[synapse]"`):
    python scripts/download_synapse_folder.py syn76285058 genie_20.0-public
"""
import csv, datetime, hashlib, os, sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python" / "src"))
from crcbpc.check_download import plan_is_registered  # noqa: E402
from crcbpc.paths import data_dir  # noqa: E402

import synapseclient  # noqa: E402
import synapseutils  # noqa: E402

# The clinical and genomic folders of CRC v2.0-public hold patient-level data. The plan is registered first.
PATIENT_DATA = {"syn39802567", "syn39802595"}


def md5(path: Path) -> str:
    h = hashlib.md5()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main(syn_id: str, label: str) -> bool:
    """Download the folder and write its manifest. True when files arrived and every checksum matches Synapse."""
    if syn_id in PATIENT_DATA and not plan_is_registered():
        sys.exit("Stopped: the README has no osf.io link. Register the plan before downloading patient-level data.")
    dest = data_dir() / label
    dest.mkdir(parents=True, exist_ok=True)
    syn = synapseclient.Synapse()
    syn.login()                                   # uses SYNAPSE_AUTH_TOKEN or ~/.synapseConfig
    files = synapseutils.syncFromSynapse(syn, syn_id, path=str(dest))
    rows = []
    for f in files:
        p = Path(f.path)
        rows.append({"synapse_id": f.id, "version": f.versionNumber, "name": p.name, "bytes": p.stat().st_size,
                     "md5_local": md5(p), "md5_synapse": getattr(f, "md5", "")})
    stamp = datetime.date.today().isoformat()
    manifest = dest / f"manifest_{label}_{stamp}.csv"
    with open(manifest, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]) if rows else ["synapse_id"])
        w.writeheader(); w.writerows(rows)
    mism = [r["name"] for r in rows if r["md5_synapse"] and r["md5_local"] != r["md5_synapse"]]
    print(f"{len(rows)} files -> {dest}\nmanifest: {manifest}\nchecksum mismatches: {mism or 'none'}")
    if not rows or mism:
        print("Download failed: " + ("no files arrived." if not rows else "download those files again."))
        return False
    print("Now add a row to docs/provenance_log.md (date, release, Synapse ID, manifest name, terms read).")
    return True


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    ok = main(sys.argv[1], sys.argv[2])
    # The download is finished and checked at this point. On Windows the Synapse client can then crash while Python
    # shuts down (exit code -1073741819, an access violation), after a complete and correct download, and the
    # workplan's Done would print STOP. So leave without that shutdown: the exit code reports the download itself.
    sys.stdout.flush()
    sys.stderr.flush()
    os._exit(0 if ok else 1)
