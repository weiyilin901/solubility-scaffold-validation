"""Fetch a pinned AqSolDB table and the original ChEMBL activity fields."""
import hashlib
import io
import json
from pathlib import Path
from time import sleep
from urllib.error import URLError
from urllib.request import urlopen

import pandas as pd

AQ_URL = ("https://raw.githubusercontent.com/mcsorkun/AqSolDB/"
          "98cdd10a372058743e4f3fb950a1c9974ec9603a/results/data_curated.csv")
AQ_SHA = "363a42a4e4ea8e6039758146d34efdd95cde2da81c665316cacc1869e0a805ed"
ASSAY = "CHEMBL3301364"
API = "https://www.ebi.ac.uk/chembl/api/data/activity.json"
FIELDS = ["activity_id", "assay_chembl_id", "molecule_chembl_id", "canonical_smiles",
          "type", "units", "relation", "value"]


def fetch(url):
    for attempt in range(3):
        try:
            with urlopen(url, timeout=90) as response:
                return response.read()
        except (URLError, TimeoutError) as exc:
            if attempt == 2:
                raise RuntimeError(f"Download failed for {url}. Check connectivity or use --offline with cached files.") from exc
            sleep(2 ** attempt)


def get_assay():
    rows = []
    while True:
        url = f"{API}?limit=1000&offset={len(rows)}&assay_chembl_id={ASSAY}"
        page = json.loads(fetch(url))
        rows.extend(page["activities"])
        if len(rows) == page["page_meta"]["total_count"]:
            break
        if not page["activities"] or not page["page_meta"]["next"]:
            raise ValueError("Incomplete ChEMBL pagination")
    frame = pd.DataFrame(rows)[FIELDS].sort_values("activity_id")
    return frame.to_csv(index=False, lineterminator="\n").encode()


def check_assay(df):
    if df.empty or df.activity_id.isna().any() or df.activity_id.duplicated().any():
        raise ValueError("Missing or repeated ChEMBL activity IDs")
    if not (df.assay_chembl_id.eq(ASSAY) & df.type.eq("Solubility") &
            df.units.eq("uM") & (df.relation.isna() | df.relation.eq("="))).all():
        raise ValueError("Expected uncensored original solubility measurements in uM")


def inputs(folder: Path, offline=False):
    folder.mkdir(parents=True, exist_ok=True)
    hashes = {}
    frames = []
    for name, download in [("aqsoldb.csv", lambda: fetch(AQ_URL)), ("chembl.csv", get_assay)]:
        path = folder / name
        if offline and not path.exists():
            raise FileNotFoundError(f"Missing {path}. Run without --offline to download it.")
        blob = path.read_bytes() if path.exists() else download()
        hashes[name] = hashlib.sha256(blob).hexdigest()
        if name == "aqsoldb.csv" and hashes[name] != AQ_SHA:
            raise ValueError("AqSolDB checksum mismatch. Use the pinned CSV without editing it.")
        frame = pd.read_csv(io.BytesIO(blob))
        if name == "chembl.csv":
            check_assay(frame)
        if not path.exists():
            path.write_bytes(blob)
        frames.append(frame)
    return frames[0], frames[1], hashes
