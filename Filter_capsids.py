#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Tue Aug 18 10:00:30 2026

@author: jaanajurvansuu

Filtering script description
This script filters the RCSB PDB virus-structure catalogue to identify complete 
eukaryotic viral particles suitable for capsid surface analysis and selects one 
representative structure per virus.

The script combines information from the previously generated entry-, assembly-, 
and polymer-entity-level RCSB datasets. 

1) It first identifies and excludes likely bacteriophage and archaeal virus structures 
using source-organism and taxonomic information. 
2) Structures containing bound macromolecular partners, such as 
antibodies, Fab fragments, nanobodies, or receptors, are also excluded because 
these molecules can mask or alter the exposed capsid surface.
3) Particle completeness is evaluated using multiple independent structural features:
global symmetry, biological-assembly oligomeric state, number of polymer instances, modeled 
residue count, molecular weight, capsid/coat-protein annotations, and 
structure-title information. 

Assemblies are classified as COMPLETE_PARTICLE, UNCERTAIN, or NOT_COMPLETE_PARTICLE. 
Icosahedral particles are assigned a spherical geometry, helical particles a rod geometry, 
and structures without sufficient symmetry information are retained as having unknown geometry.
For viruses represented by multiple complete structures, the script selects 
one preferred structure per virus. Candidates are ranked primarily by confidence 
that they represent a complete particle, followed by experimental resolution, 
modeled residue count, and assembly molecular weight.

All intermediate classifications are retained for inspection rather than discarded. 
The final best_complete_capsids.csv file contains one selected PDB biological 
assembly per virus and is designed to serve as input for subsequent calculations 
of capsid surface charge, charge heterogeneity, hydrophobicity, and related 
physicochemical properties.
"""
#!/usr/bin/env python3

import numpy as np
import pandas as pd


# ============================================================
# INPUT FILES
# ============================================================

ENTRIES_FILE = "rcsb_virus_entries.csv"
ASSEMBLIES_FILE = "rcsb_virus_assemblies.csv"
ENTITIES_FILE = "rcsb_virus_entities.csv"


# ============================================================
# OUTPUT FILES
# ============================================================

OUTPUT_ALL = "capsid_classification_all.csv"
OUTPUT_COMPLETE = "complete_particle_candidates.csv"
OUTPUT_UNCERTAIN = "uncertain_particle_candidates.csv"
OUTPUT_REJECTED = "rejected_particle_candidates.csv"

# Final file: one preferred structure per virus
OUTPUT_BEST = "best_complete_capsids.csv"


# ============================================================
# TERMS
# ============================================================

CAPSID_TERMS = [
    "capsid",
    "coat protein",
    "major capsid",
    "minor capsid",
    "virion protein",
    "structural protein",
    "virus coat",
    "viral coat",
    "vp1",
    "vp2",
    "vp3",
    "vp4",
    "vp5",
    "vp6",
    "vp7",
]


# Structures containing these are excluded from the
# first-pass surface analysis.
BOUND_PARTNER_TERMS = [
    "antibody",
    "immunoglobulin",
    "fab fragment",
    "fab heavy",
    "fab light",
    "heavy chain",
    "light chain",
    "nanobody",
    "vhh",
    "scfv",
    "single-chain variable",
    "monoclonal antibody",
    "receptor",
    "receptor ectodomain",
    "receptor domain",
    "soluble receptor",
    "designed ankyrin",
    "darpin",
]


PHAGE_TERMS = [
    "bacteriophage",
    "phage",
    "caudoviricetes",
    "uroviricota",
    "microviridae",
    "inoviridae",
    "leviviridae",
    "siphoviridae",
    "myoviridae",
    "podoviridae",
]


ARCHAEA_TERMS = [
    "archaea",
    "archaeal",
    "euryarchaeota",
    "thermoproteota",
    "thermoprotei",
    "halobacteria",
]


# Supporting evidence only.
PARTICLE_TERMS = [
    "virion",
    "virus particle",
    "viral particle",
    "complete capsid",
    "capsid",
    "empty capsid",
    "empty particle",
    "virus-like particle",
    "vlp",
]


# Evidence that the entry may represent only part
# of the particle.
PARTIAL_TERMS = [
    "capsid domain",
    "capsid fragment",
    "isolated domain",
    "protruding domain",
    "p domain",
]


# ============================================================
# HELPER FUNCTIONS
# ============================================================

def norm_text(value):
    if pd.isna(value):
        return ""
    return str(value).lower().strip()


def contains_any(value, terms):
    text = norm_text(value)

    return any(
        term.lower() in text
        for term in terms
    )


def combine_text(*values):
    return " ".join(
        norm_text(v)
        for v in values
        if not pd.isna(v)
    )


def safe_numeric(df, columns):
    for column in columns:
        if column in df.columns:
            df[column] = pd.to_numeric(
                df[column],
                errors="coerce"
            )
    return df


def join_unique(values):
    clean = {
        str(v).strip()
        for v in values
        if pd.notna(v)
        and str(v).strip()
    }

    return "; ".join(
        sorted(clean)
    )


# ============================================================
# LOAD DATA
# ============================================================

entries = pd.read_csv(
    ENTRIES_FILE
)

assemblies = pd.read_csv(
    ASSEMBLIES_FILE
)

entities = pd.read_csv(
    ENTITIES_FILE
)


print("Loaded:")
print(f"  Entries:    {len(entries)}")
print(f"  Assemblies: {len(assemblies)}")
print(f"  Entities:   {len(entities)}")


# ============================================================
# ENTITY-LEVEL CLASSIFICATION
# ============================================================

entities["taxonomy_text"] = entities.apply(
    lambda row: combine_text(
        row.get("source_organisms", ""),
        row.get("taxonomy_lineage", ""),
        row.get("description", ""),
    ),
    axis=1,
)


# ------------------------------------------------------------
# Phages
# ------------------------------------------------------------

entities["is_phage_entity"] = (
    entities["taxonomy_text"]
    .apply(
        lambda x:
        contains_any(
            x,
            PHAGE_TERMS
        )
    )
)


# ------------------------------------------------------------
# Archaeal viruses
# ------------------------------------------------------------

entities["is_archaeal_entity"] = (
    entities["taxonomy_text"]
    .apply(
        lambda x:
        contains_any(
            x,
            ARCHAEA_TERMS
        )
    )
)


# ------------------------------------------------------------
# Capsid entities
# ------------------------------------------------------------

entities["is_capsid_entity"] = (
    entities["description"]
    .apply(
        lambda x:
        contains_any(
            x,
            CAPSID_TERMS
        )
    )
)


# ------------------------------------------------------------
# Antibody/receptor/etc.
# ------------------------------------------------------------

entities["is_bound_partner"] = (
    entities["description"]
    .apply(
        lambda x:
        contains_any(
            x,
            BOUND_PARTNER_TERMS
        )
    )
)


# ============================================================
# SUMMARIZE ENTITIES PER PDB ENTRY
# ============================================================

entity_summary = (
    entities
    .groupby("PDB_ID")
    .agg(

        n_entities=(
            "entity_id",
            "count"
        ),

        n_capsid_entities=(
            "is_capsid_entity",
            "sum"
        ),

        n_bound_partner_entities=(
            "is_bound_partner",
            "sum"
        ),

        any_phage_entity=(
            "is_phage_entity",
            "max"
        ),

        any_archaeal_entity=(
            "is_archaeal_entity",
            "max"
        ),

        source_organisms=(
            "source_organisms",
            join_unique
        ),

        source_taxids=(
            "source_taxids",
            join_unique
        ),

        taxonomy_lineage=(
            "taxonomy_lineage",
            join_unique
        ),

        entity_descriptions=(
            "description",
            lambda x:
            " | ".join(
                sorted({
                    str(v).strip()
                    for v in x
                    if pd.notna(v)
                    and str(v).strip()
                })
            )
        ),
    )
    .reset_index()
)


# ============================================================
# ENTRY INFORMATION
# ============================================================

wanted_entry_columns = [
    "PDB_ID",
    "title",
    "experimental_method",
    "resolution_A",
    "structure_keyword",
    "release_date",
]

entry_columns = [
    x
    for x in wanted_entry_columns
    if x in entries.columns
]

entry_info = entries[
    entry_columns
].copy()


# ============================================================
# MERGE DATA
# ============================================================

df = assemblies.merge(
    entry_info,
    on="PDB_ID",
    how="left"
)

df = df.merge(
    entity_summary,
    on="PDB_ID",
    how="left"
)


# ============================================================
# NUMERIC COLUMNS
# ============================================================

numeric_columns = [
    "assembly_oligomeric_count",
    "polymer_entity_instance_count",
    "polymer_entity_instance_count_protein",
    "modeled_polymer_monomer_count",
    "modeled_atom_count",
    "assembly_molecular_weight_kDa",
    "resolution_A",
]

df = safe_numeric(
    df,
    numeric_columns
)


# ============================================================
# BASIC EXCLUSION FLAGS
# ============================================================

df["exclude_phage"] = (
    df["any_phage_entity"]
    .fillna(False)
    .astype(bool)
)

df["exclude_archaeal_virus"] = (
    df["any_archaeal_entity"]
    .fillna(False)
    .astype(bool)
)

df["exclude_prokaryotic_virus"] = (
    df["exclude_phage"]
    |
    df["exclude_archaeal_virus"]
)


df["has_bound_partner"] = (
    df["n_bound_partner_entities"]
    .fillna(0)
    > 0
)


df["has_capsid_entity"] = (
    df["n_capsid_entities"]
    .fillna(0)
    > 0
)


# ============================================================
# SYMMETRY
# ============================================================

symmetry_columns = [
    x
    for x in [
        "global_symmetry_symbol",
        "global_symmetry_type",
        "global_symmetry_kind",
    ]
    if x in df.columns
]


if symmetry_columns:

    df["symmetry_text"] = (
        df[symmetry_columns]
        .fillna("")
        .astype(str)
        .agg(
            " ".join,
            axis=1
        )
    )

else:

    df["symmetry_text"] = ""


df["is_icosahedral"] = (
    df["symmetry_text"]
    .str.contains(
        "icosa",
        case=False,
        na=False
    )
)


df["is_helical"] = (
    df["symmetry_text"]
    .str.contains(
        "helical",
        case=False,
        na=False
    )
)


# ============================================================
# PARTICLE SHAPE
# ============================================================

def determine_shape(row):

    if row["is_icosahedral"]:
        return "sphere"

    if row["is_helical"]:
        return "rod"

    return "unknown"


df["shape"] = df.apply(
    determine_shape,
    axis=1
)


# ============================================================
# TITLE EVIDENCE
# ============================================================

df["title_particle_evidence"] = (
    df["title"]
    .fillna("")
    .apply(
        lambda x:
        contains_any(
            x,
            PARTICLE_TERMS
        )
    )
)


df["title_partial_evidence"] = (
    df["title"]
    .fillna("")
    .apply(
        lambda x:
        contains_any(
            x,
            PARTIAL_TERMS
        )
    )
)


# ============================================================
# ASSEMBLY-SIZE EVIDENCE
# ============================================================

df["large_oligomer"] = (
    df[
        "polymer_entity_instance_count"
    ]
    .fillna(0)
    >= 30
)


df["very_large_oligomer"] = (
    df[
        "polymer_entity_instance_count"
    ]
    .fillna(0)
    >= 60
)


df["large_modeled_structure"] = (
    df[
        "modeled_polymer_monomer_count"
    ]
    .fillna(0)
    >= 3000
)


df["large_molecular_weight"] = (
    df[
        "assembly_molecular_weight_kDa"
    ]
    .fillna(0)
    >= 500
)


# ============================================================
# PARTICLE SCORE
# ============================================================

df["particle_score"] = 0


# Icosahedral symmetry is strong evidence
df.loc[
    df["is_icosahedral"],
    "particle_score"
] += 3


# Helical particle
df.loc[
    df["is_helical"],
    "particle_score"
] += 2


# 60+ repeated polymer instances
df.loc[
    df["very_large_oligomer"],
    "particle_score"
] += 3


# 30–59 instances
df.loc[
    (
        df["large_oligomer"]
        &
        ~df["very_large_oligomer"]
    ),
    "particle_score"
] += 1


# Capsid/coat annotation
df.loc[
    df["has_capsid_entity"],
    "particle_score"
] += 2


# Title evidence
df.loc[
    df["title_particle_evidence"],
    "particle_score"
] += 1


# Large complete structure
df.loc[
    df["large_modeled_structure"],
    "particle_score"
] += 1


df.loc[
    df["large_molecular_weight"],
    "particle_score"
] += 1


# Evidence for only a fragment/domain
df.loc[
    df["title_partial_evidence"],
    "particle_score"
] -= 2


# ============================================================
# PARTICLE CLASSIFICATION
# ============================================================

def classify_particle(row):

    # ----------------------------------------
    # Hard exclusions
    # ----------------------------------------

    if row["exclude_prokaryotic_virus"]:
        return "NOT_COMPLETE_PARTICLE"

    if row["has_bound_partner"]:
        return "NOT_COMPLETE_PARTICLE"

    # ----------------------------------------
    # Strong icosahedral particle
    # ----------------------------------------

    if (
        row["has_capsid_entity"]
        and
        row["is_icosahedral"]
        and
        row["very_large_oligomer"]
        and
        row["particle_score"] >= 7
    ):
        return "COMPLETE_PARTICLE"

    # ----------------------------------------
    # Strong helical particle
    # ----------------------------------------

    if (
        row["has_capsid_entity"]
        and
        row["is_helical"]
        and
        row["large_oligomer"]
        and
        row["particle_score"] >= 5
    ):
        return "COMPLETE_PARTICLE"

    # ----------------------------------------
    # Strong evidence despite missing symmetry
    # ----------------------------------------

    if (
        row["has_capsid_entity"]
        and
        row["particle_score"] >= 7
    ):
        return "COMPLETE_PARTICLE"

    # ----------------------------------------
    # Clearly insufficient particle evidence
    # ----------------------------------------

    if (
        not row["has_capsid_entity"]
        and
        not row["is_icosahedral"]
        and
        not row["is_helical"]
        and
        row["polymer_entity_instance_count"] < 30
    ):
        return "NOT_COMPLETE_PARTICLE"

    return "UNCERTAIN"


df["particle_class"] = df.apply(
    classify_particle,
    axis=1
)


# ============================================================
# EXCLUSION / REVIEW REASON
# ============================================================

def make_reason(row):

    reasons = []

    if row["exclude_phage"]:
        reasons.append(
            "phage"
        )

    if row["exclude_archaeal_virus"]:
        reasons.append(
            "archaeal virus"
        )

    if row["has_bound_partner"]:
        reasons.append(
            "antibody/receptor/bound protein"
        )

    if row["title_partial_evidence"]:
        reasons.append(
            "title suggests partial structure"
        )

    if not row["has_capsid_entity"]:
        reasons.append(
            "no capsid-like entity annotation"
        )

    if row["shape"] == "unknown":
        reasons.append(
            "particle geometry unknown"
        )

    return "; ".join(
        reasons
    )


df["review_reason"] = df.apply(
    make_reason,
    axis=1
)


# ============================================================
# SAVE ALL CLASSIFICATIONS
# ============================================================

df.to_csv(
    OUTPUT_ALL,
    index=False
)


complete = df[
    df["particle_class"]
    == "COMPLETE_PARTICLE"
].copy()


uncertain = df[
    df["particle_class"]
    == "UNCERTAIN"
].copy()


rejected = df[
    df["particle_class"]
    == "NOT_COMPLETE_PARTICLE"
].copy()


complete.to_csv(
    OUTPUT_COMPLETE,
    index=False
)

uncertain.to_csv(
    OUTPUT_UNCERTAIN,
    index=False
)

rejected.to_csv(
    OUTPUT_REJECTED,
    index=False
)


# ============================================================
# RETAIN ONLY THE BEST STRUCTURE PER VIRUS
# ============================================================
#
# "source_organisms" is used here as the virus identifier.
#
# Ranking:
#
#   1. highest particle score
#   2. known/better resolution
#   3. larger modeled residue count
#   4. larger molecular weight
#
# ============================================================


best = complete.copy()


# ------------------------------------------------------------
# Remove entries without usable organism names
# ------------------------------------------------------------

best["virus_name"] = (
    best["source_organisms"]
    .fillna("")
    .astype(str)
    .str.strip()
)


best = best[
    best["virus_name"]
    != ""
].copy()


# ------------------------------------------------------------
# Resolution ranking
#
# NaN resolution should rank worse than known resolution.
# ------------------------------------------------------------

best["_resolution_rank"] = (
    best["resolution_A"]
    .fillna(np.inf)
)


# ------------------------------------------------------------
# Missing modeled-residue/mass values rank last
# ------------------------------------------------------------

best["_residue_rank"] = (
    best["modeled_polymer_monomer_count"]
    .fillna(-1)
)


best["_mass_rank"] = (
    best["assembly_molecular_weight_kDa"]
    .fillna(-1)
)


# ------------------------------------------------------------
# Sort candidates within each virus
# ------------------------------------------------------------

best = best.sort_values(

    by=[
        "virus_name",
        "particle_score",
        "_resolution_rank",
        "_residue_rank",
        "_mass_rank",
    ],

    ascending=[
        True,    # virus name
        False,   # higher score better
        True,    # lower resolution Å better
        False,   # more modeled residues better
        False,   # larger assembly mass better
    ]
)


# ------------------------------------------------------------
# Keep first structure for each virus
# ------------------------------------------------------------

best = (
    best
    .drop_duplicates(
        subset=[
            "virus_name"
        ],
        keep="first"
    )
    .copy()
)


# Remove temporary ranking columns
best = best.drop(
    columns=[
        "_resolution_rank",
        "_residue_rank",
        "_mass_rank",
    ]
)


# ============================================================
# CREATE COLUMNS DIRECTLY USEFUL FOR SURFACE SCRIPT
# ============================================================

best["species"] = (
    best["virus_name"]
)

best["pdb_id"] = (
    best["PDB_ID"]
    .astype(str)
    .str.upper()
)


# ============================================================
# ORDER IMPORTANT COLUMNS FIRST
# ============================================================

preferred_columns = [

    "species",
    "pdb_id",
    "assembly_id",
    "shape",

    "particle_score",
    "resolution_A",

    "global_symmetry_type",
    "global_symmetry_symbol",
    "global_symmetry_kind",

    "assembly_oligomeric_details",
    "assembly_oligomeric_count",

    "polymer_entity_instance_count",

    "modeled_polymer_monomer_count",

    "assembly_molecular_weight_kDa",

    "title",

    "source_taxids",
    "taxonomy_lineage",

    "entity_descriptions",
]


preferred_columns = [
    column
    for column in preferred_columns
    if column in best.columns
]


other_columns = [
    column
    for column in best.columns
    if column not in preferred_columns
]


best = best[
    preferred_columns
    + other_columns
]


# ============================================================
# SAVE FINAL BEST STRUCTURES
# ============================================================

best.to_csv(
    OUTPUT_BEST,
    index=False
)


# ============================================================
# SUMMARY
# ============================================================

print()
print("=" * 72)
print("FILTERING SUMMARY")
print("=" * 72)

print(
    f"Biological assemblies examined: "
    f"{len(df)}"
)

print(
    f"Complete particles:              "
    f"{len(complete)}"
)

print(
    f"Uncertain:                       "
    f"{len(uncertain)}"
)

print(
    f"Rejected:                        "
    f"{len(rejected)}"
)

print()

print(
    f"Likely phage exclusions:         "
    f"{int(df['exclude_phage'].sum())}"
)

print(
    f"Likely archaeal exclusions:      "
    f"{int(df['exclude_archaeal_virus'].sum())}"
)

print(
    f"Bound-partner exclusions:        "
    f"{int(df['has_bound_partner'].sum())}"
)

print()

print(
    f"Complete assemblies before "
    f"deduplication: {len(complete)}"
)

print(
    f"Unique viruses retained: "
    f"{len(best)}"
)

print()

print("Output files:")
print(f"  {OUTPUT_ALL}")
print(f"  {OUTPUT_COMPLETE}")
print(f"  {OUTPUT_UNCERTAIN}")
print(f"  {OUTPUT_REJECTED}")
print(f"  {OUTPUT_BEST}")


# ============================================================
# DISPLAY FINAL SELECTION
# ============================================================

show_columns = [
    "species",
    "pdb_id",
    "assembly_id",
    "shape",
    "particle_score",
    "resolution_A",
    "global_symmetry_type",
    "assembly_oligomeric_details",
    "polymer_entity_instance_count",
]


show_columns = [
    column
    for column in show_columns
    if column in best.columns
]


print()
print("=" * 72)
print("BEST STRUCTURE PER VIRUS")
print("=" * 72)

print(
    best[
        show_columns
    ].to_string(
        index=False
    )
)
