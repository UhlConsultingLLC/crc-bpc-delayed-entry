"""Find the local data folder and refuse cloud-synced locations (see DATA_POLICY.md)."""
from pathlib import Path
import yaml

CLOUD_MARKERS = ("onedrive", "dropbox", "google drive", "googledrive", "icloud", "box sync")
REPO_ROOT = Path(__file__).resolve().parents[3]


def check_not_cloud(p: Path) -> Path:
    """Return p, or stop if it looks cloud-synced. Every folder that receives row-level data is checked."""
    low = str(p).lower().replace("\\", "/")
    for m in CLOUD_MARKERS:
        if m in low:
            raise ValueError(f"{p} looks cloud-synced ('{m}'). Row-level data must stay on local disk only.")
    return p


def data_dir(config: Path | None = None) -> Path:
    """Return data_dir from config/paths.yml (copy config/paths.example.yml and edit it)."""
    cfg = config or REPO_ROOT / "config" / "paths.yml"
    if not cfg.exists():
        raise FileNotFoundError(f"{cfg} not found: copy config/paths.example.yml to config/paths.yml and set data_dir")
    p = Path(yaml.safe_load(cfg.read_text(encoding="utf-8"))["data_dir"]).expanduser()
    return check_not_cloud(p)
