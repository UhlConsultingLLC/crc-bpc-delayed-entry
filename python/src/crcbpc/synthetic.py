"""Made-up data shaped like the GENIE BPC CRC v2.0-public files.

No row here describes a real person. The generator works in four steps:

1. Make up a population of people with colorectal cancer. Each person gets a true
   genotype, a true survival time and a wait from diagnosis to sequencing.
2. Keep only the people BPC could contain: those whose sequencing report came back
   while they were alive, plus a few whose report came back just after they died.
3. Follow the kept people until death, a made-up data cutoff, or loss to follow-up.
4. Write them out with the real file names and real column names.

The files hold only the columns the analysis plan uses; the real files have many
more. Clinical column names and value labels come from the BPC CRC v2.0-public
variable synopsis. The genomic files follow the GENIE formats (a MAF mutation file
and cBioPortal gene-panel files); their real names are recorded at download (plan
section 3). One extra file, truth.csv, holds what only a generator can know: each
person's true genotype group, true death time, true first-report time and true
MSI/MMR status.

Run from anywhere (writes fixtures/synthetic_v1 by default):
    .venv/Scripts/python.exe -m crcbpc.synthetic
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from crcbpc.paths import REPO_ROOT

SEED = 20261106                       # the same seed always gives the same files
N_PATIENTS = 1500                     # people in the committed fixture (enough for ~50 stage IV BRAF V600E)
DEFAULT_OUT = REPO_ROOT / "fixtures" / "synthetic_v1"
DAYS_PER_YEAR = 365.25
DAYS_PER_MONTH = DAYS_PER_YEAR / 12
WINDOW_START = pd.Timestamp("2015-01-01")   # BPC: sequencing report between these dates
WINDOW_END = pd.Timestamp("2018-04-30")
DATA_CUTOFF = pd.Timestamp("2021-03-31")    # made up: the day follow-up stops

# Each part of the generator draws from its own random stream. A part added later
# gets a new number, so it can't change the people already made.
STREAM_PEOPLE, STREAM_FOLLOW_UP, STREAM_TESTS, STREAM_MISSING = 0, 1, 2, 3
STREAM_OTHER_CANCERS, STREAM_PATHOLOGY, STREAM_SEQUENCING, STREAM_REGIMENS = 4, 5, 6, 7


def stream(seed: int, part: int) -> np.random.Generator:
    """The random-number generator for one part of the generator."""
    return np.random.default_rng(np.random.SeedSequence(seed, spawn_key=(part,)))


# ---------------------------------------------------------------------------
# The made-up truth. The real data contain nothing like this.
# ---------------------------------------------------------------------------
TRUE_MEDIAN_OS_MONTHS = {"RAS-mutant": 28.0, "BRAF V600E": 14.0, "Wild type": 36.0}  # stage IV
EARLY_STAGE_MEDIAN_OS_MONTHS = 140.0  # stages I-III
WEIBULL_SHAPE = 1.3                   # above 1: the death rate rises with time since diagnosis
# The wait to sequencing is drawn without looking at survival, so this fixture
# satisfies quasi-independence.

CHOICES = {  # column: (values, probabilities)
    "institution": (["DFCI", "MSK", "VICC"], [0.35, 0.45, 0.20]),
    "naaccr_sex_code": (["Male", "Female", "Other intersex, disorders of sexual development/DSD"],
                        [0.545, 0.45, 0.005]),
    "race_ethnicity": (["Non-Hispanic White", "Non-Hispanic Black",
                        "AAAPI (Asian, Asian American, and Pacific Islander)",
                        "Hispanic/Latinx", "Other", "Unknown"],
                       [0.74, 0.08, 0.07, 0.05, 0.02, 0.04]),
    "stage_dx": (["Stage I", "Stage II", "Stage III", "Stage I-III NOS", "Stage IV"],
                 [0.05, 0.12, 0.30, 0.03, 0.50]),
    "ca_hist_adeno_squamous": (["Adenocarcinoma", "Carcinoma", "Other histologies/mixed tumor", "Squamous cell"],
                               [0.93, 0.03, 0.035, 0.005]),
    # ICD-O-3 site codes. C18.1 is the appendix, which the plan excludes.
    "ca_d_site": (["C18.0", "C18.2", "C18.3", "C18.4", "C18.5", "C18.6", "C18.7", "C18.9", "C19.9", "C20.9", "C18.1"],
                  [0.12, 0.10, 0.03, 0.06, 0.02, 0.04, 0.25, 0.05, 0.08, 0.24, 0.01]),
}
RIGHT_COLON = ["C18.0", "C18.2", "C18.3", "C18.4"]
CRC_TYPE = {**{s: "Right colon" for s in RIGHT_COLON},
            "C18.5": "Left colon", "C18.6": "Left colon", "C18.7": "Left colon",
            "C19.9": "Rectal", "C20.9": "Rectal", "C18.9": "Other", "C18.1": "Other"}
SAMPLE_TYPES = (["Primary tumor", "Distant organ metastasis", "Lymph node metastasis",
                 "Metastasis site unspecified", "Not otherwise specified"],
                [0.60, 0.30, 0.05, 0.03, 0.02])

# Protein changes, written the way the GENIE mutation file writes them (HGVSp short form).
KRAS_HOTSPOTS = (["p.G12D", "p.G12V", "p.G13D", "p.G12C", "p.A146T", "p.Q61H", "p.G12A", "p.G12S", "p.K117N", "p.A59T"],
                 [0.33, 0.22, 0.14, 0.07, 0.06, 0.05, 0.05, 0.04, 0.02, 0.02])
NRAS_HOTSPOTS = (["p.Q61K", "p.G12D", "p.Q61R", "p.G13R", "p.Q61L"], [0.40, 0.20, 0.15, 0.15, 0.10])
BRAF_NOT_V600E = ["p.G469A", "p.D594G", "p.K601E", "p.N581S"]
KRAS_DECOYS = [("Silent", "p.L19="), ("Missense_Mutation", "p.L19F")]  # KRAS calls that must NOT count
OTHER_GENES = {  # gene: (share of tumors carrying a call, the calls it can carry)
    "APC": (0.75, [("Nonsense_Mutation", "p.R1450*"), ("Frame_Shift_Del", "p.E1309Dfs*4")]),
    "TP53": (0.60, [("Missense_Mutation", "p.R175H"), ("Missense_Mutation", "p.R273H"), ("Nonsense_Mutation", "p.R213*")]),
    "PIK3CA": (0.15, [("Missense_Mutation", "p.E545K"), ("Missense_Mutation", "p.H1047R")]),
    "SMAD4": (0.12, [("Missense_Mutation", "p.R361H")]),
    "FBXW7": (0.08, [("Missense_Mutation", "p.R465C")]),
    "PTEN": (0.04, [("Nonsense_Mutation", "p.R130*")]),
    "ERBB2": (0.03, [("Missense_Mutation", "p.S310F")]),
}

# MSI-H (microsatellite instability, high) and dMMR (deficient mismatch repair) are one biology seen by
# two tests. It is commoner with BRAF V600E and rarer with RAS mutations. Shares are made up.
TRUE_MSI_H_SHARE = {"RAS-mutant": 0.03, "BRAF V600E": 0.32, "Wild type": 0.09}
# Pathology result labels, word for word from the variable synopsis.
MSI_LABEL = {"MSI-H": "MSI-H: HIGH", "MSS": "MSS: STABLE",
             "MSI-L": "MSI-L: LOW or instability in < 30% of microsatellite markers",
             "unclear": "Indeterminate/Not stated"}
MMR_LABEL = {"dMMR": "Loss of nuclear expression of one or more MMR proteins; deficient mismatch repair",
             "pMMR": ("No loss of nuclear expression of MMR proteins: No evidence of deficient mismatch repair "
                      "(low probability of MSI-H): proficient"),
             "unclear": "Indeterminate/Not stated"}
SPECIMEN_SLOTS = 45                    # a pathology report lists up to 45 specimens: path_ca_type1 ... path_ca_type45
RESULT_SLOTS = ["", "_2", "_3"]        # up to three MSI and three MMR results per report, each with its own date
SECOND_CANCER_TYPES = (["Prostate Cancer", "Breast Cancer", "Uterus Cancer NOS", "Melanoma", "Bladder Cancer",
                        "Colon Cancer", "Rectum and Rectosigmoid Cancer", "Thyroid Cancer"],
                       [0.22, 0.20, 0.10, 0.10, 0.10, 0.14, 0.06, 0.08])
COLORECTAL_TYPES = ["Colon Cancer", "Colon/Rectum Cancer", "Rectum and Rectosigmoid Cancer"]
# Drug regimens, written as BPC writes them: the drug names in alphabetical order, comma-separated.
# An investigational drug's name is masked in the public release.
FIRST_LINE = (["Fluorouracil, Leucovorin Calcium, Oxaliplatin",                    # FOLFOX
               "Bevacizumab, Fluorouracil, Leucovorin Calcium, Oxaliplatin",       # FOLFOX + bevacizumab
               "Capecitabine, Oxaliplatin",                                         # CAPOX
               "Fluorouracil, Irinotecan Hydrochloride, Leucovorin Calcium",        # FOLFIRI
               "Capecitabine"],
              [0.30, 0.30, 0.15, 0.15, 0.10])
LATER_LINES = (["Bevacizumab, Fluorouracil, Irinotecan Hydrochloride, Leucovorin Calcium",
                "Fluorouracil, Irinotecan Hydrochloride, Leucovorin Calcium",
                "Cetuximab, Irinotecan Hydrochloride",
                "Capecitabine",
                "Investigational Drug"],
               [0.35, 0.25, 0.15, 0.15, 0.10])

# Made-up gene panels (not real assays). VICC-PANEL-1 leaves out NRAS on purpose.
CORE = ["APC", "BRAF", "KRAS", "NRAS", "PIK3CA", "SMAD4", "TP53"]
PANELS = {
    "DFCI-PANEL-1": CORE + ["FBXW7"],
    "DFCI-PANEL-2": CORE + ["ERBB2", "FBXW7", "PTEN"],
    "MSK-PANEL-1": CORE + ["ERBB2", "FBXW7"],
    "MSK-PANEL-2": CORE + ["ERBB2", "FBXW7", "PTEN"],
    "VICC-PANEL-1": [g for g in CORE if g != "NRAS"],
    "VICC-PANEL-2": CORE + ["PTEN"],
}
PANEL_CHOICE = {"DFCI": (["DFCI-PANEL-1", "DFCI-PANEL-2"], [0.4, 0.6]),
                "MSK": (["MSK-PANEL-1", "MSK-PANEL-2"], [0.3, 0.7]),
                "VICC": (["VICC-PANEL-1", "VICC-PANEL-2"], [0.5, 0.5])}


# ---------------------------------------------------------------------------
# Steps 1-3: people
# ---------------------------------------------------------------------------
def draw_tumor(rng: np.random.Generator) -> tuple[str, list[tuple[str, str, str]]]:
    """One tumor: its true genotype group and its true mutations as (gene, class, protein change)."""
    driver = rng.choice(["KRAS", "NRAS", "BRAF V600E", "none"], p=[0.44, 0.04, 0.09, 0.43])
    co_mutant = driver == "BRAF V600E" and rng.random() < 0.05   # rare: V600E plus a KRAS hotspot
    calls = []
    if driver == "KRAS" or co_mutant:
        calls.append(("KRAS", "Missense_Mutation", str(rng.choice(KRAS_HOTSPOTS[0], p=KRAS_HOTSPOTS[1]))))
    if driver == "NRAS":
        calls.append(("NRAS", "Missense_Mutation", str(rng.choice(NRAS_HOTSPOTS[0], p=NRAS_HOTSPOTS[1]))))
    if driver == "BRAF V600E":
        calls.append(("BRAF", "Missense_Mutation", "p.V600E"))
    elif rng.random() < 0.03:
        calls.append(("BRAF", "Missense_Mutation", str(rng.choice(BRAF_NOT_V600E))))
    if driver != "KRAS" and rng.random() < 0.02:
        calls.append(("KRAS", *KRAS_DECOYS[rng.integers(len(KRAS_DECOYS))]))
    for gene, (share, options) in OTHER_GENES.items():
        if rng.random() < share:
            calls.append((gene, *options[rng.integers(len(options))]))
    if driver in ("KRAS", "NRAS") or co_mutant:
        group = "RAS-mutant"
    elif driver == "BRAF V600E":
        group = "BRAF V600E"
    else:
        group = "Wild type"
    return group, calls


def draw_population(rng: np.random.Generator, n: int) -> pd.DataFrame:
    """Step 1: n made-up people with colorectal cancer. Times are in days."""
    people = pd.DataFrame({col: rng.choice(values, size=n, p=p) for col, (values, p) in CHOICES.items()})
    people["age_dx_exact"] = np.clip(rng.normal(58, 13, size=n), 20, 93)
    tumors = [draw_tumor(rng) for _ in range(n)]
    people["true_group"] = [group for group, _ in tumors]
    people["calls"] = [calls for _, calls in tumors]
    # BRAF V600E tumors sit in the right colon more often, as they do in real data.
    move = (people["true_group"] == "BRAF V600E").to_numpy() & (rng.random(n) < 0.5)
    people.loc[move, "ca_d_site"] = rng.choice(RIGHT_COLON, size=move.sum())
    people["crc_type"] = people["ca_d_site"].map(CRC_TYPE)

    # True survival from diagnosis: a Weibull curve with the median set for each group.
    stage4 = (people["stage_dx"] == "Stage IV").to_numpy()
    median_months = np.where(stage4, people["true_group"].map(TRUE_MEDIAN_OS_MONTHS), EARLY_STAGE_MEDIAN_OS_MONTHS)
    scale = median_months * DAYS_PER_MONTH / np.log(2) ** (1 / WEIBULL_SHAPE)
    people["true_death_day"] = np.ceil(scale * rng.weibull(WEIBULL_SHAPE, size=n)).astype(int)

    # The wait from diagnosis to the first sequencing report. Earlier stages are often
    # sequenced only when the cancer comes back, so they wait longer.
    wait = np.where(stage4, 14 + rng.exponential(210, size=n), 30 + rng.exponential(700, size=n))
    before_dx = rng.random(n) < 0.01                 # a few reports dated just before diagnosis
    wait[before_dx] = -rng.integers(1, 40, size=before_dx.sum())
    people["wait_days"] = np.round(wait).astype(int)

    # Calendar: the report falls inside the BPC window; diagnosis came wait_days earlier.
    people["report_day"] = rng.integers(0, (WINDOW_END - WINDOW_START).days + 1, size=n)  # days after 2015-01-01
    people["dx_day"] = people["report_day"] - people["wait_days"]                          # negative = before 2015
    return people


def keep_sequenced(people: pd.DataFrame, rng: np.random.Generator) -> pd.DataFrame:
    """Step 2: BPC holds only people whose tumor was sequenced. Keep everyone whose report
    came back while they were alive, and 30% of those whose report came back within 30 days after death."""
    alive_at_report = people["true_death_day"] > people["wait_days"]
    just_after_death = ~alive_at_report & (people["wait_days"] - people["true_death_day"] < 30)
    lucky = rng.random(len(people)) < 0.30
    return people[alive_at_report | (just_after_death & lucky)].reset_index(drop=True)


def add_follow_up(people: pd.DataFrame, rng: np.random.Generator) -> pd.DataFrame:
    """Step 3: follow each person until death, the data cutoff, or loss to follow-up.
    Being sequenced is itself a contact, so loss to follow-up can only begin after the first report."""
    to_cutoff = (DATA_CUTOFF - WINDOW_START).days - people["dx_day"]
    lost = people["wait_days"].clip(lower=0) + np.ceil(rng.exponential(10 * DAYS_PER_YEAR, size=len(people))).astype(int)
    last_seen = np.minimum(to_cutoff, lost)
    people["died"] = (people["true_death_day"] <= last_seen).astype(int)
    people["exit_day"] = np.where(people["died"] == 1, people["true_death_day"], last_seen)
    return people


def make_people(n: int, seed: int) -> pd.DataFrame:
    """Steps 1-3: draw people in batches until n were sequenced, then follow them up."""
    rng = stream(seed, STREAM_PEOPLE)
    batches, kept = [], 0
    while kept < n:
        batch = keep_sequenced(draw_population(rng, 2 * n), rng)
        batches.append(batch)
        kept += len(batch)
    people = pd.concat(batches, ignore_index=True).iloc[:n].copy()
    people = add_follow_up(people, stream(seed, STREAM_FOLLOW_UP))
    people["record_id"] = [f"GENIE-{inst}-S{i:05d}" for i, inst in enumerate(people["institution"], start=1)]

    # Cancer numbering (ca_seq): 0 = the person's only cancer. About 7% have a second cancer later,
    # so their colorectal cancer is number 1, "the first of two or more" (see make_other_cancers).
    people["ca_seq"] = (rng.random(n) < 0.07).astype(int)
    # Ages are stored as days since birth ("days from date of birth to ...").
    people["dob_dx_days"] = np.round(people["age_dx_exact"] * DAYS_PER_YEAR).astype(int)
    return people


# ---------------------------------------------------------------------------
# Step 4: the BPC tables
# ---------------------------------------------------------------------------
def make_tests(people: pd.DataFrame, rng: np.random.Generator) -> pd.DataFrame:
    """One row per sequencing report. Everyone has a first report; some have a second."""
    rows = []
    for p in people.itertuples(index=False):
        panels, chance = PANEL_CHOICE[p.institution]
        first = str(rng.choice(panels, p=chance))
        rows.append((p.record_id, 1, p.wait_days, first))
        u = rng.random()
        if u < 0.02:      # a second sample reported the same day, on the other panel
            rows.append((p.record_id, 2, p.wait_days, next(x for x in panels if x != first)))
        elif u < 0.20:    # a later second report, if the person was still being followed
            later = p.wait_days + 60 + int(rng.exponential(400))
            if later < p.exit_day:
                rows.append((p.record_id, 2, later, str(rng.choice(panels))))
    tests = pd.DataFrame(rows, columns=["record_id", "cpt_number", "wait_days", "cpt_seq_assay_id"])
    tests["cpt_genie_sample_id"] = tests["record_id"] + "-T" + tests["cpt_number"].astype(str).str.zfill(2)
    tests["sample_type"] = rng.choice(SAMPLE_TYPES[0], size=len(tests), p=SAMPLE_TYPES[1])
    tests["coadread"] = rng.random(len(tests)) < 0.10   # some samples carry the combined OncoTree code
    return tests


def make_mutations(people: pd.DataFrame, tests: pd.DataFrame) -> pd.DataFrame:
    """A sample's calls are its tumor's true mutations, but only in genes its panel covers."""
    calls = people.set_index("record_id")["calls"]
    rows = []
    for t in tests.itertuples(index=False):
        covered = PANELS[t.cpt_seq_assay_id]
        for gene, variant_class, protein_change in calls[t.record_id]:
            if gene in covered:
                rows.append((gene, variant_class, protein_change, t.cpt_genie_sample_id))
    maf = pd.DataFrame(rows, columns=["Hugo_Symbol", "Variant_Classification", "HGVSp_Short", "Tumor_Sample_Barcode"])
    return maf.sort_values(["Tumor_Sample_Barcode", "Hugo_Symbol"], kind="stable").reset_index(drop=True)


def withhold(values, hide) -> pd.Series:
    """BPC's privacy rule: blank out a value wherever `hide` is true."""
    return pd.Series(values).reset_index(drop=True).mask(np.asarray(hide))


def make_other_cancers(people: pd.DataFrame, rng: np.random.Generator) -> pd.DataFrame:
    """The non-index cancer file: a later, second cancer for everyone whose colorectal cancer is number 1.
    It is diagnosed between the colorectal diagnosis and the last contact. `day` (days after the colorectal
    diagnosis) is for the pathology reports and isn't written out."""
    p = people[people["ca_seq"] == 1].reset_index(drop=True)
    day = np.round(rng.uniform(0.1, 0.9, size=len(p)) * p["exit_day"]).astype(int)
    dob_dx = p["dob_dx_days"] + day
    return pd.DataFrame({
        "cohort": "CRC",
        "record_id": p["record_id"],
        "institution": p["institution"],
        "ca_seq": 2,
        "redcap_ca_index": "No",
        "ca_type": rng.choice(SECOND_CANCER_TYPES[0], size=len(p), p=SECOND_CANCER_TYPES[1]),
        "dob_ca_dx_days": withhold(pd.array(dob_dx, dtype="Int64"), dob_dx / DAYS_PER_YEAR >= 90),
        "release_version": "2.0-public",
        "day": day,
    })


def make_regimens(people: pd.DataFrame, rng: np.random.Generator, hide_survival) -> pd.DataFrame:
    """The regimen file: one row per drug regimen for the index cancer.

    Most people with stage IV disease get chemotherapy soon after diagnosis, and some go on to later
    lines; fewer people diagnosed at stages I-III get any. A regimen can start only while the person
    is still followed, and a few first regimens start just before the diagnosis date. Survival from
    the start of each regimen (tt_os_g_days) is the survival from diagnosis minus the start day, and
    is withheld wherever survival from diagnosis is (`hide_survival`)."""
    stage4 = (people["stage_dx"] == "Stage IV").to_numpy()
    n = len(people)
    treated = rng.random(n) < np.where(stage4, 0.85, 0.35)
    first = np.where(stage4, 10 + rng.exponential(30, size=n), 30 + rng.exponential(40, size=n))
    early = rng.random(n) < 0.03                          # a few start before the diagnosis date
    first[early] = -rng.integers(1, 31, size=early.sum())
    lines = 1 + rng.poisson(np.where(stage4, 1.2, 0.3))
    hide = np.asarray(hide_survival)
    rows = []
    for i, p in enumerate(people.itertuples(index=False)):
        if not treated[i]:
            continue
        start = int(round(first[i]))
        for k in range(1, min(lines[i], 5) + 1):
            if start >= p.exit_day:                       # no regimen after the last contact
                break
            values, chance = FIRST_LINE if k == 1 else LATER_LINES
            drugs = rng.choice(values, p=chance)
            rows.append((p.record_id, p.institution, p.ca_seq, k, str(drugs), start,
                         p.exit_day - start, p.died, hide[i]))
            start += 90 + int(rng.exponential(150))
    r = pd.DataFrame(rows, columns=["record_id", "institution", "ca_seq", "regimen_number", "regimen_drugs",
                                    "dx_reg_start_int", "os_days", "died", "hide"])
    return pd.DataFrame({
        "cohort": "CRC",
        "record_id": r["record_id"],
        "institution": r["institution"],
        "ca_seq": r["ca_seq"],
        "regimen_number": r["regimen_number"],
        "regimen_number_within_cancer": r["regimen_number"],   # every regimen here is for the index cancer
        "redcap_ca_index": "Yes",
        "drugs_num": r["regimen_drugs"].str.count(",") + 1,
        "regimen_drugs": r["regimen_drugs"],
        "dx_reg_start_int": r["dx_reg_start_int"],
        "os_g_status": withhold(pd.array(r["died"], dtype="Int64"), r["hide"]),
        "tt_os_g_days": withhold(pd.array(r["os_days"], dtype="Int64"), r["hide"]),
        "release_version": "2.0-public",
    })


def draw_results(rng: np.random.Generator, msi_h: bool, kinds: list[str], discordance: bool) -> list[tuple[str, str]]:
    """The results one report gives, as (test, label). An indeterminate result is sometimes repeated."""
    results = []
    for kind in kinds:
        if rng.random() < 0.05:
            reading = "unclear"
        elif kind == "MSI":
            reading = "MSI-H" if msi_h else str(rng.choice(["MSS", "MSI-L"], p=[0.85, 0.15]))
        else:
            reading = "dMMR" if msi_h else "pMMR"
        results.append((kind, reading))
    if discordance and len(kinds) == 2 and rng.random() < (0.10 if msi_h else 0.01):
        # The two tests disagree: staining looks intact in an MSI-H tumor, or PCR misreads a stable one.
        results = [("MSI", "MSI-H"), ("MMR", "pMMR")]
    return results


def make_pathology(people: pd.DataFrame, other: pd.DataFrame,
                   rng: np.random.Generator) -> tuple[pd.DataFrame, list[str]]:
    """One row per pathology report, with MSI and MMR results where the tumor was tested, and each
    person's true MSI/MMR status.

    Report 1 is the diagnostic biopsy or surgery, near diagnosis. Some people have a report 2, a later
    procedure. Someone with a second cancer has a report on it, which may carry its own MMR result."""
    other_by_id = other.set_index("record_id")
    rows, true_status = [], []
    for p in people.itertuples(index=False):
        msi_h = bool(rng.random() < TRUE_MSI_H_SHARE[p.true_group])
        true_status.append("MSI-H/dMMR" if msi_h else "MSS/pMMR")
        crc = "Rectum and Rectosigmoid Cancer" if p.crc_type == "Rectal" else "Colon Cancer"
        if rng.random() < 0.10:
            crc = "Colon/Rectum Cancer"
        reports = []                                         # (day, specimen labels, [(test, reading, test day)])

        def tested(day, labels, kinds, msi_h, discordance):
            out = []
            for test, reading in draw_results(rng, msi_h, kinds, discordance):
                test_day = day + 4 + int(rng.exponential(8))
                out.append((test, reading, test_day))
                if reading == "unclear" and rng.random() < 0.7:          # sent out again, reported later
                    truth = {"MSI": "MSI-H" if msi_h else "MSS", "MMR": "dMMR" if msi_h else "pMMR"}[test]
                    out.append((test, truth, test_day + 20 + int(rng.exponential(150))))
            reports.append((day, labels, out))

        def specimens(label):
            n = int(rng.choice([1, 2, 3], p=[0.70, 0.25, 0.05]))
            slots = [None] * n
            slots[int(rng.integers(n))] = label              # the cancer may be any specimen, not just the first
            return slots

        day1 = min(int(rng.integers(0, 15)), p.exit_day)
        kinds = []
        if rng.random() < 0.78:
            kinds = [["MMR"], ["MSI"], ["MSI", "MMR"]][int(rng.choice(3, p=[0.62, 0.16, 0.22]))]
        tested(day1, specimens(crc), kinds, msi_h, discordance=True)
        if rng.random() < 0.45 and p.exit_day > 60:
            day2 = int(rng.integers(30, int(0.9 * p.exit_day) + 1))
            label = crc if rng.random() < 0.85 else None     # no cancer left in the specimen
            again = label is not None and rng.random() < (0.06 if kinds else 0.35)
            tested(day2, specimens(label), ["MMR"] if again else [], msi_h, discordance=False)
        if p.record_id in other_by_id.index:
            o = other_by_id.loc[p.record_id]
            second_msi_h = rng.random() < 0.25
            mmr = o.ca_type in COLORECTAL_TYPES + ["Uterus Cancer NOS"] and rng.random() < 0.8
            tested(int(o.day), specimens(o.ca_type), ["MMR"] if mmr else [], second_msi_h, discordance=False)

        for number, (day, labels, results) in enumerate(sorted(reports, key=lambda r: r[0]), start=1):
            row = {"record_id": p.record_id, "institution": p.institution, "path_proc_number": number,
                   "path_rep_number": 1, "day": day, "dob_dx_days": p.dob_dx_days, "exit_day": p.exit_day,
                   "path_num_spec": len(labels), "msi_testing": "No", "mmr_testing": "No"}
            row.update({f"path_ca_type{i}": (labels[i - 1] if i <= len(labels) else None)
                        for i in range(1, SPECIMEN_SLOTS + 1)})
            for test in ("MSI", "MMR"):
                mine = [(reading, d) for t, reading, d in results if t == test][:len(RESULT_SLOTS)]
                if mine:
                    row[f"{test.lower()}_testing"] = "Yes"
                for slot, (reading, d) in zip(RESULT_SLOTS, mine):
                    row[f"{test.lower()}_result{slot}"] = (MSI_LABEL if test == "MSI" else MMR_LABEL)[reading]
                    row[f"{test.lower()}_day{slot}"] = min(d, p.exit_day)
            rows.append(row)

    path = pd.DataFrame(rows)
    hide = path["dob_dx_days"] + path["day"] >= 90 * DAYS_PER_YEAR
    out = pd.DataFrame({
        "cohort": "CRC", "record_id": path["record_id"], "institution": path["institution"],
        "path_proc_number": path["path_proc_number"], "path_rep_number": path["path_rep_number"],
        "path_proc_int": withhold(pd.array(path["dob_dx_days"] + path["day"], dtype="Int64"), hide),
        "dx_path_proc_days": withhold(pd.array(path["day"], dtype="Int64"), hide),
        "path_num_spec": path["path_num_spec"],
        **{f"path_ca_type{i}": path[f"path_ca_type{i}"] for i in range(1, SPECIMEN_SLOTS + 1)},
    })
    unknown_date = rng.random(len(path) * 6).reshape(len(path), 6) < 0.015     # a few test dates are missing
    for test in ("msi", "mmr"):
        out[f"{test}_testing"] = path[f"{test}_testing"]
        for slot in RESULT_SLOTS:
            k = 2 * RESULT_SLOTS.index(slot) + (test == "mmr")
            dob_test = path["dob_dx_days"] + path.get(f"{test}_day{slot}", pd.Series(np.nan, index=path.index))
            out[f"{test}_prepaint{slot}"] = withhold(pd.array(dob_test.round(), dtype="Int64"),
                                                     (dob_test >= 90 * DAYS_PER_YEAR) | unknown_date[:, k])
        for slot in RESULT_SLOTS:
            out[f"{test}_result{slot}"] = path.get(f"{test}_result{slot}", pd.Series(None, index=path.index, dtype=object))
    out["release_version"] = "2.0-public"
    return out, true_status


def make_tables(n: int = N_PATIENTS, seed: int = SEED) -> dict[str, pd.DataFrame]:
    """Every file of the fixture, keyed by file name."""
    people = make_people(n, seed)
    tests = make_tests(people, stream(seed, STREAM_TESTS))
    maf = make_mutations(people, tests)

    # Privacy (HIPAA): BPC withholds any time interval that reveals an age of 90 or over.
    over89_at_dx = people["dob_dx_days"] / DAYS_PER_YEAR >= 90
    over89_at_exit = (people["dob_dx_days"] + people["exit_day"]) / DAYS_PER_YEAR >= 90
    birth = WINDOW_START + pd.to_timedelta(people["dx_day"] - people["dob_dx_days"], unit="D")

    patient = pd.DataFrame({
        "cohort": "CRC",
        "record_id": people["record_id"],
        "institution": people["institution"],
        "redacted": np.where(over89_at_exit, "Yes", "No"),
        "birth_year": withhold(pd.array(birth.dt.year, dtype="Int64"), over89_at_exit),
        "naaccr_sex_code": people["naaccr_sex_code"],
        "race_ethnicity": people["race_ethnicity"],
        "n_cancers_index": 1,
        "n_cpt_pt": people["record_id"].map(tests["record_id"].value_counts()),
        "release_version": "2.0-public",
    })

    cancer = pd.DataFrame({
        "cohort": "CRC",
        "record_id": people["record_id"],
        "institution": people["institution"],
        "ca_seq": people["ca_seq"],
        "redcap_ca_index": "Yes",
        "ca_type": np.where(people["crc_type"] == "Rectal", "Rectum and Rectosigmoid Cancer", "Colon Cancer"),
        "dob_ca_dx_days": withhold(pd.array(people["dob_dx_days"], dtype="Int64"), over89_at_dx),
        "age_dx": withhold(pd.array(people["dob_dx_days"] // DAYS_PER_YEAR, dtype="Int64"), over89_at_dx),
        "ca_d_site": people["ca_d_site"],
        "ca_hist_adeno_squamous": people["ca_hist_adeno_squamous"],
        "stage_dx": people["stage_dx"],
        "crc_type": people["crc_type"],
        "os_dx_status": withhold(pd.array(people["died"], dtype="Int64"), over89_at_exit),
        "tt_os_dx_days": withhold(pd.array(people["exit_day"], dtype="Int64"), over89_at_exit),
        "tt_os_dx_mos": withhold(np.round(people["exit_day"] / DAYS_PER_MONTH, 2), over89_at_exit),
        "release_version": "2.0-public",
    })

    t = tests.merge(people[["record_id", "institution", "ca_seq", "crc_type", "dob_dx_days", "dx_day",
                            "true_death_day", "died", "exit_day"]], on="record_id")
    dob_report = t["dob_dx_days"] + t["wait_days"]
    over89_at_report = (dob_report / DAYS_PER_YEAR >= 90).to_numpy()
    unknown_date = stream(seed, STREAM_MISSING).random(len(t)) < 0.01      # a few report dates are missing
    hide_report = over89_at_report | unknown_date
    # The year of sequencing: the sample is sequenced 1 to 4 weeks before the report. A year alone reveals
    # no age, so only a report whose date is unknown loses it.
    lag = stream(seed, STREAM_SEQUENCING).integers(7, 29, size=len(t))
    sequenced = WINDOW_START + pd.to_timedelta(t["dx_day"] + t["wait_days"] - lag, unit="D")
    oncotree = np.where(t["crc_type"] == "Rectal", "READ", "COAD")
    test_table = pd.DataFrame({
        "cohort": "CRC",
        "record_id": t["record_id"],
        "institution": t["institution"],
        "cpt_number": t["cpt_number"],
        "ca_seq": t["ca_seq"],
        "cpt_n_ca_seq": 1,
        "dob_cpt_report_days": withhold(pd.array(dob_report, dtype="Int64"), hide_report),
        "dx_cpt_rep_days": withhold(pd.array(t["wait_days"], dtype="Int64"), hide_report),
        "dx_cpt_rep_mos": withhold(np.round(t["wait_days"] / DAYS_PER_MONTH, 2), hide_report),
        "cpt_report_post_death": ((t["died"] == 1) & (t["wait_days"] >= t["true_death_day"])).astype(int),
        "cpt_report_post_last_alive": (t["wait_days"] >= t["exit_day"]).astype(int),
        "cpt_genie_sample_id": t["cpt_genie_sample_id"],
        "cpt_oncotree_code": np.where(t["coadread"], "COADREAD", oncotree),
        "sample_type": t["sample_type"],
        "cpt_seq_assay_id": t["cpt_seq_assay_id"],
        "cpt_seq_date": withhold(sequenced.dt.year.astype(str), unknown_date),   # text in the release
        "release_version": "2.0-public",
    })

    other = make_other_cancers(people, stream(seed, STREAM_OTHER_CANCERS))
    pathology, true_msi = make_pathology(people, other, stream(seed, STREAM_PATHOLOGY))
    regimens = make_regimens(people, stream(seed, STREAM_REGIMENS), over89_at_exit)

    truth = pd.DataFrame({
        "record_id": people["record_id"],
        "true_group": people["true_group"],
        "stage_dx": people["stage_dx"],
        "true_death_day": people["true_death_day"],
        "true_first_report_day": people["wait_days"],
        "true_msi": true_msi,
    })
    return {
        "patient_level_dataset.csv": patient.sort_values("record_id").reset_index(drop=True),
        "cancer_level_dataset_index.csv": cancer.sort_values("record_id").reset_index(drop=True),
        "cancer_level_dataset_non_index.csv": other.drop(columns="day").sort_values("record_id").reset_index(drop=True),
        "cancer_panel_test_level_dataset.csv": test_table.sort_values(["record_id", "cpt_number"]).reset_index(drop=True),
        "pathology_report_level_dataset.csv": pathology.sort_values(["record_id", "path_proc_number"]).reset_index(drop=True),
        "regimen_cancer_level_dataset.csv": regimens.sort_values(["record_id", "regimen_number"]).reset_index(drop=True),
        "data_mutations_extended.txt": maf,
        "truth.csv": truth.sort_values("record_id").reset_index(drop=True),
    }


def panel_file_text(panel: str) -> str:
    """A gene-panel file in the cBioPortal format GENIE uses."""
    return (f"stable_id: {panel}\n"
            "description: made-up panel for tests, not a real assay\n"
            "gene_list:\t" + "\t".join(PANELS[panel]) + "\n")


def write_fixture(out: Path = DEFAULT_OUT, n: int = N_PATIENTS, seed: int = SEED) -> dict[str, pd.DataFrame]:
    """Write every file of the fixture to `out` (LF line endings, so the bytes match on every system)."""
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    tables = make_tables(n, seed)
    for name, df in tables.items():
        df.to_csv(out / name, index=False, sep="\t" if name.endswith(".txt") else ",", lineterminator="\n")
    for panel in PANELS:
        (out / f"data_gene_panel_{panel}.txt").write_text(panel_file_text(panel), encoding="utf-8", newline="\n")
    (out / "README.md").write_text(
        "# synthetic_v1\n\n"
        "Made-up data shaped like the GENIE BPC CRC v2.0-public files. No real patients.\n\n"
        f"Made by `python -m crcbpc.synthetic --n {n} --seed {seed}` (python/src/crcbpc/synthetic.py).\n"
        "Don't edit these files by hand: change the generator and run it again.\n"
        "`truth.csv` is not a BPC file. It holds what only the generator knows.\n",
        encoding="utf-8", newline="\n")
    return tables


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(description="Write made-up data shaped like the BPC CRC files.")
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT)
    ap.add_argument("--n", type=int, default=N_PATIENTS)
    ap.add_argument("--seed", type=int, default=SEED)
    a = ap.parse_args(argv)
    tables = write_fixture(a.out, a.n, a.seed)
    for name, df in tables.items():
        print(f"{name:40s} {len(df):5d} rows")


if __name__ == "__main__":
    main()
