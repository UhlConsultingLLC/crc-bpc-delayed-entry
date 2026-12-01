"""The check to run right after downloading the data, before anything is analyzed.

    python -m crcbpc.check_download <clinical folder> <genomic folder> <work folder>

It asks one question: are these the files the plan and the code expect? It checks the folders, the files
(present, and byte for byte what Synapse holds), that every file can be read, that every column the code uses
is there with values of the right kind, that coded columns hold only the documented values, that the units are
what the code assumes, and that the files link to each other. Then it runs the cohort rules once, to see that
they run. It looks at no result: no survival estimate, and no count of deaths.

Each check ends as one of:
    pass     as expected
    FAIL     the analysis would break or quietly go wrong: stop here
    review   the plan already says what happens to these rows, so the run can go on, but read the count
    skipped  doesn't apply, or can't run until a failure above is fixed

The report is written so it is safe to show to someone else: it holds file names, check names and counts, and
any count from 1 to 10 appears as "<11". It never prints a patient, a sample or a line of a file, and an error
from a file reader is cut down to its type and column name, because the full message quotes the line it broke on.

To try it on the made-up data, add --rehearsal: the checks that only make sense for the real release are skipped.
"""
from __future__ import annotations

import argparse
import hashlib
import re
from dataclasses import dataclass
from pathlib import Path

import duckdb
import yaml

from crcbpc import cohort, covariates, db, msi
from crcbpc.paths import REPO_ROOT, check_not_cloud

EXPECTED_YML = REPO_ROOT / "sql" / "00_expected_release.yml"
README = REPO_ROOT / "README.md"
REPORT_FILE = "check_download_report.txt"
COUNTS_FILE = "check_download_counts.csv"      # table, rows: scripts/r_check_download.R compares its own counts

PASS, FAIL, REVIEW, SKIPPED = "pass", "FAIL", "review", "skipped"
GENES = ("KRAS", "NRAS", "BRAF")
VARIANT_CLASSES = ("Missense_Mutation", "In_Frame_Del", "In_Frame_Ins")
COLORECTAL_SPECIMENS = ("Colon Cancer", "Colon/Rectum Cancer", "Rectum and Rectosigmoid Cancer")
COVERAGE_FILES = msi.PANEL_SIZE_FILES   # plan 4a: a coverage file would change how panels are read
MIN_CALL_LINK = 0.80     # share of report samples that should have at least one mutation call
MAX_UNIT_MISMATCH = 0.01  # share of rows allowed to disagree in the unit checks

# What each link check in sql/01_link_checks.sql means if it finds rows: FAIL, or review with the plan's answer.
LINK_CHECKS = {
    "patient_id_unique": (FAIL, ""),
    "patient_has_cancer": (REVIEW, "excluded at the first step of the flow diagram"),
    "cancer_has_patient": (FAIL, ""),
    "cancer_key_unique": (FAIL, ""),
    "report_has_cancer": (REVIEW, "not used: only reports for the index cancer are joined"),
    "report_sample_unique": (FAIL, ""),
    "report_number_unique": (FAIL, ""),
    "report_has_panel": (REVIEW, "a first report with no panel file is excluded at the genotype step"),
    "mutation_has_report": (REVIEW, "calls for a sample outside the report file are not used"),
    "call_gene_on_panel": (REVIEW, "the data guide warns gene names can differ between sources; see the KRAS, NRAS, BRAF check"),
    "other_cancer_has_patient": (REVIEW, "not used"),
    "other_cancer_not_index": (FAIL, ""),
    "other_cancer_flag_blank": (REVIEW, "only the index file defines BPC Project cancers; see the check on colorectal site codes"),
    "pathology_has_patient": (REVIEW, "not used"),
    "pathology_key_unique": (REVIEW, "a repeated report can't change an any-result rule"),
    "regimen_number_unique": (REVIEW, "only the index cancer matters; see the check on index-cancer regimens"),
    "report_seq_year_is_a_year": (FAIL, ""),
}


@dataclass(frozen=True)
class Check:
    section: str
    name: str
    status: str
    detail: str = ""


def show(n: int) -> str:
    """A count as the report prints it: any count from 1 to 10 is "<11"."""
    return "<11" if 1 <= n <= 10 else f"{n:,}"


def shape(text: str) -> str:
    """A value's form with its content removed: digits become 9 and letters A, so ">32485" is ">99999"."""
    return re.sub(r"[A-Za-z]", "A", re.sub(r"[0-9]", "9", text))[:24]


def safe_error(e: Exception) -> str:
    """What may be said about an error from reading a file. The full message quotes the line it broke on."""
    column = re.search(r'converting column "?([\w.]+)"?', str(e))
    return type(e).__name__ + (f" in column {column.group(1)}" if column else "")


def plain(text: str) -> str:
    """Text that any console can print."""
    return text.encode("ascii", "replace").decode("ascii")


def plan_is_registered(readme: Path = README) -> bool:
    """True once the README carries the plan's OSF link, which replaces the placeholder there."""
    return "osf.io/" in readme.read_text(encoding="utf-8").lower()


def md5(path: Path) -> str:
    h = hashlib.md5()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def folder_of(row_folder: str, clinical: Path, genomic: Path) -> Path:
    return clinical if row_folder == "clinical" else genomic


# ---- A. Folders and safety ----
def check_folders(clinical: Path, genomic: Path, work: Path, rehearsal: bool, readme: Path) -> list[Check]:
    s = "A. Folders and safety"
    out = []
    for label, p in (("clinical", clinical), ("genomic", genomic)):
        out.append(Check(s, f"The {label} folder exists", PASS if p.is_dir() else FAIL, "" if p.is_dir() else str(p)))
    for label, p in (("clinical", clinical), ("genomic", genomic), ("work", work)):
        try:
            check_not_cloud(p.resolve())
            out.append(Check(s, f"The {label} folder is not cloud-synced", PASS))
        except ValueError:
            out.append(Check(s, f"The {label} folder is not cloud-synced", FAIL, "row-level data must stay on local disk"))
    inside = REPO_ROOT.resolve() in work.resolve().parents
    out.append(Check(s, "The work folder is outside the repository", FAIL if inside else PASS))
    if rehearsal:
        for name in ("The data folders are outside the repository", "The plan is registered", "No made-up data in the folders"):
            out.append(Check(s, name, SKIPPED, "rehearsal"))
        return out
    inside = [p.name for p in (clinical, genomic) if REPO_ROOT.resolve() in p.resolve().parents]
    out.append(Check(s, "The data folders are outside the repository", FAIL if inside else PASS, ", ".join(inside)))
    registered = plan_is_registered(readme)
    out.append(Check(s, "The plan is registered", PASS if registered else FAIL,
                     "" if registered else "the README has no osf.io link: the plan must be registered before the data are downloaded"))
    made_up = [str(p) for p in (clinical, genomic) if (p / db.TRUTH[0]).exists()]
    out.append(Check(s, "No made-up data in the folders", FAIL if made_up else PASS, "truth.csv is there" if made_up else ""))
    return out


# ---- B. The files themselves ----
def check_files(clinical: Path, genomic: Path, expected: dict, rehearsal: bool) -> list[Check]:
    s = "B. The files themselves"
    out = []
    needed = {name: folder_of(folder, clinical, genomic) for name, folder, _ in db.RAW_FILES.values()}
    missing = [n for n, f in needed.items() if not (f / n).exists()]
    out.append(Check(s, "Every file the analysis reads is there", FAIL if missing else PASS, ", ".join(missing)))
    panels = sorted(genomic.glob(db.PANEL_FILES)) if genomic.is_dir() else []
    out.append(Check(s, "The gene-panel files are there", PASS if panels else FAIL, f"{len(panels)} files"))
    coverage = [p.name for pattern in COVERAGE_FILES for p in genomic.glob(pattern)] if genomic.is_dir() else []
    out.append(Check(s, "No panel coverage file (the plan then reads panels gene by gene)", FAIL if coverage else PASS,
                     f"plan 4a needs a codon-level check with {coverage}, and that code isn't written" if coverage else ""))
    if rehearsal:
        out.append(Check(s, "Size and checksum of each file match Synapse", SKIPPED, "rehearsal"))
        return out

    for used, label, bad in ((True, "file the analysis reads", FAIL), (False, "other file in the release", REVIEW)):
        rows = [f for f in expected["files"] if f["used"] is used]
        absent, wrong_size, wrong_md5 = [], [], []
        for f in rows:
            p = folder_of(f["folder"], clinical, genomic) / f["name"]
            if not p.exists():
                absent.append(f["name"])
            elif p.stat().st_size != f["bytes"]:
                wrong_size.append(f["name"])
            elif md5(p) != f["md5"]:
                wrong_md5.append(f["name"])
        for name, found in (("is there", absent), ("has the size Synapse reports", wrong_size),
                            ("has the checksum Synapse reports", wrong_md5)):
            out.append(Check(s, f"Every {label} {name} ({len(rows)} files)", bad if found else PASS, ", ".join(found)))
    for label, p in (("clinical", clinical), ("genomic", genomic)):
        found = bool(list(p.glob("manifest_*.csv"))) if p.is_dir() else False
        out.append(Check(s, f"The {label} download left its checksum manifest", PASS if found else FAIL,
                         "" if found else "needed for docs/provenance_log.md"))
    return out


# ---- C. Reading the files ----
def text_table(table: str) -> str:
    return f"text_{table}"


def read_as_text(con: duckdb.DuckDBPyConnection, table: str, path: Path) -> None:
    """Read a file with every column as text, so a bad value can be counted instead of stopping the read."""
    delim = "\t" if path.suffix == ".txt" else ","
    con.execute(f"CREATE OR REPLACE TABLE {text_table(table)} AS SELECT * FROM read_csv({db.sql_text(path.as_posix())}, "
                f"header = true, delim = {db.sql_text(delim)}, all_varchar = true, nullstr = '', sample_size = -1)")


def check_reading(con: duckdb.DuckDBPyConnection, clinical: Path, genomic: Path) -> tuple[list[Check], set[str]]:
    """One check per property, over all the files. Returns the checks and the tables that could be read."""
    s = "C. Reading the files"
    not_utf8, unreadable, empty, missing_cols, bad_values, na_text = [], [], [], [], [], []
    readable = set()
    for table, (name, folder, types) in db.RAW_FILES.items():
        path = folder_of(folder, clinical, genomic) / name
        if not path.exists():
            continue
        try:
            path.read_bytes().decode("utf-8")
        except UnicodeDecodeError:
            not_utf8.append(name)
            continue
        try:
            read_as_text(con, table, path)
        except duckdb.Error as e:
            unreadable.append(f"{name} ({safe_error(e)})")
            continue
        readable.add(table)
        t = text_table(table)
        if db.scalar(con, f"SELECT count(*) FROM {t}") == 0:
            empty.append(name)
        have = {r[0] for r in con.execute(f"SELECT column_name FROM (DESCRIBE {t})").fetchall()}
        absent = [c for c in types if c not in have]
        if absent:
            missing_cols.append(f"{name}: {', '.join(absent)}")
        for col, kind in types.items():
            if col not in have:
                continue
            q = f'"{col}"'
            n_na = db.scalar(con, f"SELECT count(*) FROM {t} WHERE trim({q}) = 'NA'")
            if n_na:
                na_text.append(f"{col}: {show(n_na)}")
            if kind == "VARCHAR":
                continue
            bad = f"nullif(trim({q}), '') IS NOT NULL AND trim({q}) <> 'NA' AND TRY_CAST(trim({q}) AS {kind}) IS NULL"
            n = db.scalar(con, f"SELECT count(*) FROM {t} WHERE {bad}")
            if n:
                forms = [plain(shape(r[0])) for r in con.execute(f"SELECT DISTINCT {q} FROM {t} WHERE {bad} LIMIT 5").fetchall()]
                bad_values.append(f"{col} should be {kind}: {show(n)} values like {sorted(set(forms))}")
    out = [Check(s, "Every file is valid UTF-8 text", FAIL if not_utf8 else PASS, ", ".join(not_utf8)),
           Check(s, "Every file can be read", FAIL if unreadable else PASS, "; ".join(unreadable)),
           Check(s, "No file is empty", FAIL if empty else PASS, ", ".join(empty)),
           Check(s, "Every column the code uses is there", FAIL if missing_cols else PASS, "; ".join(missing_cols)),
           Check(s, "Every value converts to the type the code reads it as", FAIL if bad_values else PASS, "; ".join(bad_values)),
           Check(s, "No column uses the text NA for a missing value", REVIEW if na_text else PASS,
                 "read as missing, as genieBPC does: " + "; ".join(na_text) if na_text else "")]
    return out, readable


def check_panels(genomic: Path, expected: dict, rehearsal: bool) -> list[Check]:
    s = "D. Gene panels"
    bad, not_all_three, all_three = [], [], []
    names = []
    for path in sorted(genomic.glob(db.PANEL_FILES)) if genomic.is_dir() else []:
        try:
            panel, genes = db.read_panel_file(path)
        except (KeyError, ValueError, UnicodeDecodeError):
            bad.append(path.name)
            continue
        names.append(panel)
        if path.name != f"data_gene_panel_{panel}.txt" or len(genes) < 2:
            bad.append(path.name)
        elif set(GENES) <= set(genes):
            all_three.append(panel)
        else:
            not_all_three.append(panel)
    out = [Check(s, "Each panel file names its panel and lists its genes", FAIL if bad else PASS, ", ".join(bad)),
           Check(s, "At least one panel reads KRAS, NRAS and BRAF", PASS if all_three else FAIL, f"{len(all_three)} panels do")]
    if not_all_three:
        out.append(Check(s, "Every panel reads KRAS, NRAS and BRAF", REVIEW,
                         "tumors on these are excluded at the genotype step: " + ", ".join(not_all_three)))
    else:
        out.append(Check(s, "Every panel reads KRAS, NRAS and BRAF", PASS))
    if rehearsal:
        out.append(Check(s, "The panels are the ones in the release", SKIPPED, "rehearsal"))
    else:
        differ = sorted(set(names) ^ set(expected["panels"]))
        out.append(Check(s, "The panels are the ones in the release", FAIL if differ else PASS, ", ".join(differ)))
    return out


# ---- E. Documented values ----
def check_values(con: duckdb.DuckDBPyConnection, readable: set[str], expected: dict) -> list[Check]:
    s = "E. Coded values"
    blocking, review, checked = [], [], 0
    have = {t: {r[0] for r in con.execute(f"SELECT column_name FROM (DESCRIBE {text_table(t)})").fetchall()} for t in readable}
    for table, columns in expected["values"].items():
        if table not in readable:
            continue
        for col, spec in columns.items():
            if col not in have[table]:
                continue
            checked += 1
            allowed = ", ".join(db.sql_text(v.strip()) for v in spec["allowed"])
            rows = con.execute(f"""SELECT trim("{col}"), count(*) FROM {text_table(table)}
                                   WHERE nullif(trim("{col}"), '') IS NOT NULL AND trim("{col}") <> 'NA'
                                     AND trim("{col}") NOT IN ({allowed}) GROUP BY 1 ORDER BY 1""").fetchall()
            if rows:
                listed = "; ".join(f"{plain(str(v))[:60]!r} {show(n)}" for v, n in rows[:5])
                (blocking if spec["stops"] else review).append(f"{table}.{col}: {listed}")
    out = [Check(s, f"Coded columns the rules read hold only documented values ({checked} columns)",
                 FAIL if blocking else PASS, " | ".join(blocking))]
    if review:
        out.append(Check(s, "Descriptive columns hold only documented values", REVIEW, " | ".join(review)))
    else:
        out.append(Check(s, "Descriptive columns hold only documented values", PASS))
    return out


def has_value(con, table: str, column: str, values: tuple[str, ...], exact: bool = False) -> list[str]:
    """Which of `values` never appear in the column. All of them, if the column itself is missing."""
    if column not in {r[0] for r in con.execute(f"SELECT column_name FROM (DESCRIBE {text_table(table)})").fetchall()}:
        return list(values)
    col = f'"{column}"' if exact else f'trim("{column}")'
    found = {r[0] for r in con.execute(f"SELECT DISTINCT {col} FROM {text_table(table)}").fetchall()}
    return [v for v in values if v not in found]


def check_labels(con: duckdb.DuckDBPyConnection, readable: set[str], rehearsal: bool = False) -> list[Check]:
    """Labels the rules search for by exact text: if the spelling differed, a rule would quietly match nobody."""
    s = "E. Coded values"
    out = []
    if {"raw_cancer", "raw_mutation", "raw_pathology"} - readable:
        return [Check(s, "The labels the rules search for are in the files", SKIPPED, "a file above can't be read")]
    gone = has_value(con, "raw_cancer", "stage_dx", ("Stage IV",), exact=True)
    out.append(Check(s, "The label Stage IV is spelled exactly so (genieBPC matches it exactly)", FAIL if gone else PASS))
    gone = has_value(con, "raw_mutation", "Hugo_Symbol", GENES)
    out.append(Check(s, "KRAS, NRAS and BRAF appear in the mutation file", FAIL if gone else PASS, ", ".join(gone)))
    gone = has_value(con, "raw_mutation", "Variant_Classification", VARIANT_CLASSES)
    out.append(Check(s, "Missense variants are labeled Missense_Mutation", FAIL if "Missense_Mutation" in gone else PASS))
    gone = [v for v in gone if v != "Missense_Mutation"]
    out.append(Check(s, "The in-frame variant classes appear in the mutation file", REVIEW if gone else PASS,
                     "not in the file, or spelled differently (a rule would skip them): " + ", ".join(gone) if gone else ""))
    gone = has_value(con, "raw_mutation", "HGVSp_Short", ("p.V600E",))
    out.append(Check(s, "The protein change p.V600E is written in that form", FAIL if gone else PASS))
    columns = [r[0] for r in con.execute(f"SELECT column_name FROM (DESCRIBE {text_table('raw_pathology')})").fetchall()
               if re.fullmatch(r"path_ca_type\d+", r[0])]
    found = set()
    for c in columns:
        found |= {r[0] for r in con.execute(f'SELECT DISTINCT trim("{c}") FROM {text_table("raw_pathology")}').fetchall()}
    out.append(Check(s, "A colorectal specimen label appears in the pathology file", PASS if found & set(COLORECTAL_SPECIMENS) else FAIL))
    # S1 leaves out a patient with any colorectal cancer in the non-index file (plan section 4b), matched by
    # the same three labels. A colorectal-sounding label spelled otherwise would be missed without a word.
    name = "Colorectal primaries in the non-index cancer file use the labels the S1 rule matches"
    if "raw_cancer_other" not in readable:
        out.append(Check(s, name, SKIPPED, "the non-index cancer file can't be read"))
    elif "ca_type" not in {r[0] for r in con.execute(f"SELECT column_name FROM (DESCRIBE {text_table('raw_cancer_other')})").fetchall()}:
        out.append(Check(s, name, FAIL, "the file has no ca_type column"))
    else:
        types = {r[0] for r in con.execute(f'SELECT DISTINCT trim("ca_type") FROM {text_table("raw_cancer_other")}').fetchall()}
        near = sorted(t for t in types if t and re.search(r"colo|rect", t, re.I) and t not in COLORECTAL_SPECIMENS)
        out.append(Check(s, name, REVIEW if near else PASS,
                         "spelled otherwise, so S1 would keep these patients: " + ", ".join(near) if near else ""))
    out.append(check_colorectal_sites(con, readable, rehearsal))
    return out


# ICD-O-3 site codes of the colon (C18), rectosigmoid junction (C19) and rectum (C20), less C18.1, the appendix,
# which the file types as "Appendix Cancer" and whose pathology reports aren't labeled colorectal.
COLORECTAL_SITES = r"^C(18\.[02-9]|19|20)"


def check_colorectal_sites(con: duckdb.DuckDBPyConnection, readable: set[str], rehearsal: bool) -> Check:
    """S1 leaves out a patient with another colorectal primary, found by its cancer type (plan section 4b). A
    colorectal cancer whose type is blank or "Other" would be missed, so check every cancer at a colorectal site
    code is typed as colorectal. The release has non-index cancers with a blank type (seen 2026-11-11)."""
    s = "E. Coded values"
    name = "Non-index cancers at a colorectal site are typed as colorectal (S1 finds them by type)"
    if "raw_cancer_other" not in readable:
        return Check(s, name, SKIPPED, "the non-index cancer file can't be read")
    columns = {r[0] for r in con.execute(f"SELECT column_name FROM (DESCRIBE {text_table('raw_cancer_other')})").fetchall()}
    if not {"ca_type", "ca_d_site"} <= columns:
        if rehearsal:
            return Check(s, name, SKIPPED, "the made-up file has no site codes")
        return Check(s, name, FAIL, "the file has no ca_type or ca_d_site column")
    labels = ", ".join(db.sql_text(t) for t in COLORECTAL_SPECIMENS)
    n = con.execute(f"""SELECT count(*) FROM {text_table('raw_cancer_other')}
                        WHERE regexp_matches(trim(ca_d_site), {db.sql_text(COLORECTAL_SITES)})
                          AND coalesce(trim(ca_type), '') NOT IN ({labels})""").fetchone()[0]
    return Check(s, name, FAIL if n else PASS, f"{show(n)} cancers: S1 would keep these patients" if n else "")


# ---- F. Links, units and a trial build ----
def share_over(con, query: str) -> tuple[int, int]:
    return con.execute(query).fetchall()[0]


def unit_check(s: str, name: str, con, query: str, too_many: str = FAIL) -> Check:
    """A check that two columns agree. `query` returns (rows that disagree, rows compared). More than 1% disagreeing
    is `too_many`; fewer is only reported."""
    bad, total = share_over(con, query)
    if total == 0:
        return Check(s, name, FAIL, "no rows to compare")
    return Check(s, name, too_many if bad / total > MAX_UNIT_MISMATCH else (REVIEW if bad else PASS),
                 f"{show(bad)} of {show(total)} rows disagree" if bad else "")


def check_links(con: duckdb.DuckDBPyConnection) -> list[Check]:
    s = "F. Links between the files"
    counts = db.run_checks(con)
    unlisted = sorted(set(counts) - set(LINK_CHECKS))
    out = [Check(s, "Every link check has a stated meaning", FAIL if unlisted else PASS, ", ".join(unlisted))]
    for name, n in counts.items():
        status, why = LINK_CHECKS.get(name, (FAIL, ""))
        out.append(Check(s, name, PASS if n == 0 else status, f"{show(n)} rows" + (f": {why}" if why else "") if n else ""))

    with_calls, reports = share_over(con, """
        SELECT count(DISTINCT r.cpt_genie_sample_id) FILTER (WHERE m.Tumor_Sample_Barcode IS NOT NULL),
               count(DISTINCT r.cpt_genie_sample_id)
        FROM raw_report AS r LEFT JOIN raw_mutation AS m ON m.Tumor_Sample_Barcode = r.cpt_genie_sample_id""")
    linked = reports > 0 and with_calls / reports >= MIN_CALL_LINK
    out.append(Check(s, f"Most report samples have mutation calls (at least {MIN_CALL_LINK:.0%})", PASS if linked else FAIL,
                     "" if linked else "the sample IDs may not match, which would make every tumor look wild type"))
    n = db.scalar(con, """
        SELECT count(*) FROM raw_mutation AS m
        JOIN raw_report AS r ON r.cpt_genie_sample_id = m.Tumor_Sample_Barcode
        LEFT JOIN raw_panel_gene AS g ON g.panel = r.cpt_seq_assay_id AND g.gene = m.Hugo_Symbol
        WHERE m.Hugo_Symbol IN ('KRAS', 'NRAS', 'BRAF') AND g.gene IS NULL""")
    out.append(Check(s, "KRAS, NRAS and BRAF calls are on panels that list those genes", REVIEW if n else PASS,
                     f"{show(n)} calls: not used, plan 4a" if n else ""))
    n = db.scalar(con, """
        SELECT count(*) FROM (
            SELECT r.record_id FROM raw_regimen AS r
            JOIN raw_cancer AS c ON c.record_id = r.record_id AND c.ca_seq = r.ca_seq
            GROUP BY r.record_id, r.ca_seq, r.regimen_number_within_cancer HAVING count(*) > 1)""")
    out.append(Check(s, "An index cancer's regimens have different numbers", FAIL if n else PASS, f"{show(n)} cases" if n else ""))
    n = db.scalar(con, """
        SELECT count(*) FROM raw_cancer AS c
        LEFT JOIN raw_report AS r ON r.record_id = c.record_id AND r.ca_seq = c.ca_seq WHERE r.record_id IS NULL""")
    out.append(Check(s, "Every index cancer has a sequencing report (the data guide says so)", REVIEW if n else PASS,
                     f"{show(n)} cancers: excluded at the has-report step" if n else ""))
    n = db.scalar(con, """
        SELECT count(*) FROM raw_cancer
        WHERE trim(stage_dx) = 'Stage IV' AND nullif(trim(ca_hist_adeno_squamous), '') IS NULL""")
    out.append(Check(s, "Stage IV cancers have a histology", REVIEW if n else PASS,
                     f"{show(n)} blank: the plan keeps them, genieBPC leaves them out, so D4's first check counts them as not compared" if n else ""))
    n = db.scalar(con, """
        SELECT count(*) FROM (
            SELECT ca_seq < lag(ca_seq) OVER (PARTITION BY record_id ORDER BY rowid) AS out_of_order FROM raw_cancer)
        WHERE out_of_order""")
    out.append(Check(s, "A patient's cancers are in ca_seq order in the file (genieBPC goes by file order)", REVIEW if n else PASS,
                     f"{show(n)} patients: D4's first check counts them as not compared" if n else ""))
    return out


def check_units(con: duckdb.DuckDBPyConnection) -> list[Check]:
    s = "G. Ranges and units"
    return [
        unit_check(s, "Report months match report days (days / 30.4375, within 0.5 month)", con, """
            SELECT count(*) FILTER (WHERE abs(dx_cpt_rep_mos - dx_cpt_rep_days / 30.4375) > 0.5), count(*)
            FROM raw_report WHERE dx_cpt_rep_mos IS NOT NULL AND dx_cpt_rep_days IS NOT NULL"""),
        unit_check(s, "Age at diagnosis is in years (matches days from birth, within 1.5 years)", con, """
            SELECT count(*) FILTER (WHERE abs(age_dx - dob_ca_dx_days / 365.25) > 1.5), count(*)
            FROM raw_cancer WHERE age_dx IS NOT NULL AND dob_ca_dx_days IS NOT NULL"""),
        unit_check(s, "Report day from birth = diagnosis day from birth + report day from diagnosis (within 1.5 days)", con, """
            SELECT count(*) FILTER (WHERE abs(r.dob_cpt_report_days - c.dob_ca_dx_days - r.dx_cpt_rep_days) > 1.5), count(*)
            FROM raw_report AS r JOIN raw_cancer AS c ON c.record_id = r.record_id AND c.ca_seq = r.ca_seq
            WHERE r.dob_cpt_report_days IS NOT NULL AND c.dob_ca_dx_days IS NOT NULL AND r.dx_cpt_rep_days IS NOT NULL""",
                   too_many=REVIEW),     # no rule adds these up, so a difference is worth reading but breaks nothing
        unit_check(s, "Age at diagnosis is between 0 and 120", con, """
            SELECT count(*) FILTER (WHERE age_dx < 0 OR age_dx > 120), count(*) FROM raw_cancer WHERE age_dx IS NOT NULL"""),
        unit_check(s, "Year of birth is between 1900 and 2010", con, """
            SELECT count(*) FILTER (WHERE birth_year < 1900 OR birth_year > 2010), count(*) FROM raw_patient WHERE birth_year IS NOT NULL"""),
        unit_check(s, "Survival times are not negative", con, """
            SELECT count(*) FILTER (WHERE tt_os_dx_days < 0), count(*) FROM raw_cancer WHERE tt_os_dx_days IS NOT NULL"""),
    ]


def check_build(con: duckdb.DuckDBPyConnection) -> list[Check]:
    """Run the cohort rules, the MSI/MMR groups and the covariates once, to see that they run. Nothing is counted."""
    s = "H. A trial build"
    out = []
    for name, step in (("The cohort rules run", cohort.build_cohort), ("The MSI/MMR rules run, and know every result label", msi.build_msi_mmr),
                       ("The covariates build", covariates.build_covariates)):
        try:
            step(con)
            out.append(Check(s, name, PASS))
        except Exception as e:      # any failure here is what this check exists to find
            out.append(Check(s, name, FAIL, safe_error(e)))
            break
    return out


# ---- All of it ----
def run_checks(clinical: Path, genomic: Path, work: Path, rehearsal: bool = False,
               expected_yml: Path = EXPECTED_YML, readme: Path = README) -> tuple[list[Check], dict[str, int]]:
    """Every check, in order, and the row count of each raw table (empty if the files couldn't be loaded)."""
    expected = yaml.safe_load(expected_yml.read_text(encoding="utf-8"))
    checks = check_folders(clinical, genomic, work, rehearsal, readme)
    checks += check_files(clinical, genomic, expected, rehearsal)
    if not (clinical.is_dir() and genomic.is_dir()):
        return checks, {}
    scratch = duckdb.connect()
    reading, readable = check_reading(scratch, clinical, genomic)
    checks += reading
    checks += check_panels(genomic, expected, rehearsal)
    checks += check_values(scratch, readable, expected)
    checks += check_labels(scratch, readable, rehearsal)
    scratch.close()

    s = "F. Links between the files"
    if any(c.status == FAIL for c in checks if c.section.startswith(("B.", "C."))):
        checks.append(Check(s, "The links, units and trial build", SKIPPED, "they can't run until the failures above are fixed"))
        return checks, {}
    try:
        con = db.load(clinical, genomic)
    except Exception as e:      # any failure here is what this check exists to find
        checks.append(Check(s, "The analysis code can load every file", FAIL, safe_error(e)))
        return checks, {}
    checks.append(Check(s, "The analysis code can load every file", PASS))
    checks += check_links(con)
    checks += check_units(con)
    checks += check_build(con)
    tables = [*db.RAW_FILES, "raw_panel_gene"]
    counts = {t: db.scalar(con, f"SELECT count(*) FROM {t}") for t in tables}
    con.close()
    return checks, counts


def verdict(checks: list[Check]) -> str:
    failed, review = (sum(c.status == s for c in checks) for s in (FAIL, REVIEW))
    if failed:
        return f"STOP: {failed} checks failed. Don't run the analysis until each one is understood and fixed."
    if review:
        return f"PASSED, with {review} items to read. Read each one and note it in the run log, then go on."
    return "PASSED: every check passed. Go on to the next step."


def report(checks: list[Check], title: str = "Check of the downloaded files") -> str:
    lines = [title, "=" * len(title)]
    section = None
    for c in checks:
        if c.section != section:
            section = c.section
            lines += ["", section]
        lines.append(f"  {c.status:<8} {plain(c.name)}" + (f"  [{plain(c.detail)}]" if c.detail else ""))
    tally = {s: sum(c.status == s for c in checks) for s in (PASS, FAIL, REVIEW, SKIPPED)}
    lines += ["", f"{tally[PASS]} passed, {tally[FAIL]} failed, {tally[REVIEW]} to read, {tally[SKIPPED]} skipped", "", "RESULT: " + verdict(checks), ""]
    return "\n".join(lines)


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(description="Check the downloaded files before anything is analyzed.")
    ap.add_argument("clinical", type=Path, help="folder with the clinical files")
    ap.add_argument("genomic", type=Path, help="folder with the genomic files")
    ap.add_argument("work", type=Path, help="local folder for the report (not cloud-synced)")
    ap.add_argument("--rehearsal", action="store_true", help="the made-up data: skip the checks only the real release can pass")
    a = ap.parse_args(argv)
    work = check_not_cloud(a.work.resolve())
    work.mkdir(parents=True, exist_ok=True)
    checks, counts = run_checks(a.clinical.resolve(), a.genomic.resolve(), work, a.rehearsal)
    text = report(checks)
    (work / REPORT_FILE).write_text(text, encoding="utf-8", newline="\n")
    if counts:
        rows = "".join(f"{t},{n}\n" for t, n in counts.items())
        (work / COUNTS_FILE).write_text("table,rows\n" + rows, encoding="utf-8", newline="\n")
    print(text)
    print("report:", work / REPORT_FILE)
    if any(c.status == FAIL for c in checks):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
