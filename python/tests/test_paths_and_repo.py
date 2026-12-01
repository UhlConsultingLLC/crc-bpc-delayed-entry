from pathlib import Path
import pytest
from crcbpc.paths import data_dir, REPO_ROOT

ALLOWED_DATA_DIRS = {"fixtures", "outputs"}           # the only places small data files may live in the repo
DATA_SUFFIXES = {".csv", ".tsv", ".txt", ".parquet", ".rds", ".maf", ".seg", ".xlsx", ".sas7bdat", ".feather", ".h5ad", ".duckdb"}
IGNORE = {".git", ".venv", "venv", "renv", "__pycache__", ".pytest_cache", "node_modules"}
ALLOWED_TEXT_NAMES = {"packages.txt", "analysis_packages.txt", "requirements.txt", "LICENSE.txt"}  # package lists, not data


def test_cloud_synced_data_dir_is_refused(tmp_path):
    cfg = tmp_path / "paths.yml"
    cfg.write_text("data_dir: C:/Users/me/OneDrive/Desktop/data\n", encoding="utf-8")
    with pytest.raises(ValueError):
        data_dir(cfg)


def test_local_data_dir_is_accepted(tmp_path):
    cfg = tmp_path / "paths.yml"
    cfg.write_text("data_dir: C:/Users/me/Portfolio_Data/project\n", encoding="utf-8")
    assert data_dir(cfg) == Path("C:/Users/me/Portfolio_Data/project")


def test_no_data_files_outside_fixtures_and_outputs():
    """Fails if a data-like file is committed anywhere but fixtures/ or outputs/ (guards against leaking real data)."""
    bad = []
    for p in REPO_ROOT.rglob("*"):
        parts = set(p.relative_to(REPO_ROOT).parts)
        if parts & IGNORE or any(x.endswith(".egg-info") for x in parts) or not p.is_file():
            continue
        top = p.relative_to(REPO_ROOT).parts[0]
        if p.suffix.lower() in DATA_SUFFIXES and top not in ALLOWED_DATA_DIRS and p.name not in ALLOWED_TEXT_NAMES:
            bad.append(str(p.relative_to(REPO_ROOT)))
    assert not bad, f"data-like files outside fixtures/ or outputs/: {bad}"


def test_no_large_files():
    big = [str(p.relative_to(REPO_ROOT)) for p in REPO_ROOT.rglob("*")
           if p.is_file() and not (set(p.relative_to(REPO_ROOT).parts) & IGNORE) and p.stat().st_size > 5_000_000]
    assert not big, f"files over 5 MB (real data?): {big}"
