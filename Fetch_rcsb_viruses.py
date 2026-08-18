#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon Aug 17 16:32:45 2026

@author: jaanajurvansuu

This script builds a raw catalogue of virus-related structures from the RCSB Protein Data Bank.
It first searches RCSB for entries whose Structure Keyword contains VIRUS. 

For every matching PDB entry, it then retrieves metadata at three levels:

-- Entry level -- 
PDB ID, 
title, 
experimental method, 
resolution, 
release date, 
deposited residue and atom counts, 
polymer-entity counts, and 
available biological assemblies.

-- Biological assembly level --
assembly ID, 
global symmetry, 
oligomeric state/stoichiometry, 
polymer-chain counts, 
modeled residue and atom counts, and 
molecular weight. 

-- Polymer entity level -- 
protein/RNA/DNA entity description, 
chain IDs, 
sequence length, 
molecular weight, 
source organism, 
NCBI taxonomy ID, 
taxonomy lineage, and 
UniProt/reference identifiers. 


The script produces three CSV files:

rcsb_virus_entries.csv
rcsb_virus_assemblies.csv
rcsb_virus_entities.csv

"""

import time
import requests
import pandas as pd


# ============================================================
# SETTINGS
# ============================================================

SEARCH_URL = "https://search.rcsb.org/rcsbsearch/v2/query"
DATA_URL = "https://data.rcsb.org/rest/v1/core"

TIMEOUT = 60
PAGE_SIZE = 500
SLEEP = 0.03


# ============================================================
# GENERAL HELPERS
# ============================================================

def get_json(url):

    r = requests.get(
        url,
        timeout=TIMEOUT
    )

    if not r.ok:
        print(f"\nGET failed: {url}")
        print(r.text[:1000])
        r.raise_for_status()

    return r.json()


def nested_get(obj, keys, default=None):

    x = obj

    for key in keys:

        if not isinstance(x, dict):
            return default

        x = x.get(key)

        if x is None:
            return default

    return x


def unique_join(values):

    clean = []

    for value in values:

        if value is None:
            continue

        value = str(value).strip()

        if value:
            clean.append(value)

    return "; ".join(
        sorted(set(clean))
    )


# ============================================================
# 1. SEARCH STRUCTURE KEYWORD = VIRUS
# ============================================================

def search_virus_entries():

    all_ids = []
    start = 0

    while True:

        query = {

            "query": {
                "type": "terminal",
                "service": "text",

                "parameters": {
                    "attribute":
                        "struct_keywords.pdbx_keywords",

                    "operator":
                        "contains_phrase",

                    "value":
                        "VIRUS"
                }
            },

            "return_type": "entry",

            "request_options": {

                "paginate": {
                    "start": start,
                    "rows": PAGE_SIZE
                },

                "results_verbosity": "compact",

                # Experimental PDB structures only
                "results_content_type": [
                    "experimental"
                ]
            }
        }

        r = requests.post(
            SEARCH_URL,
            json=query,
            timeout=TIMEOUT
        )

        if r.status_code == 204:
            break

        if not r.ok:

            print("\nRCSB SEARCH ERROR:")
            print(r.text)

            r.raise_for_status()

        data = r.json()

        hits = data.get(
            "result_set",
            []
        )

        if not hits:
            break

        # compact verbosity -> simple strings
        for hit in hits:

            if isinstance(hit, str):
                all_ids.append(hit)

            else:
                all_ids.append(
                    hit["identifier"]
                )

        print(
            f"Retrieved {len(all_ids)} / "
            f"{data.get('total_count', '?')}"
        )

        if len(hits) < PAGE_SIZE:
            break

        start += PAGE_SIZE

    return sorted(
        set(all_ids)
    )


# ============================================================
# 2. ENTRY DATA
# ============================================================

def get_entry(pdb_id):

    return get_json(
        f"{DATA_URL}/entry/{pdb_id}"
    )


# ============================================================
# 3. ASSEMBLY DATA
# ============================================================

def get_assembly(pdb_id, assembly_id):

    return get_json(
        f"{DATA_URL}/assembly/"
        f"{pdb_id}/{assembly_id}"
    )


# ============================================================
# 4. POLYMER ENTITY DATA
# ============================================================

def get_polymer_entity(
    pdb_id,
    entity_id
):

    return get_json(
        f"{DATA_URL}/polymer_entity/"
        f"{pdb_id}/{entity_id}"
    )


# ============================================================
# EXTRACT EXPERIMENTAL METHOD
# ============================================================

def extract_methods(entry):

    methods = []

    for item in entry.get(
        "exptl",
        []
    ):

        if isinstance(item, dict):

            method = item.get(
                "method"
            )

            if method:
                methods.append(method)

    return unique_join(methods)


# ============================================================
# EXTRACT RESOLUTION
# ============================================================

def extract_resolution(entry):

    values = nested_get(

        entry,

        [
            "rcsb_entry_info",
            "resolution_combined"
        ],

        []
    )

    if (
        isinstance(values, list)
        and values
    ):

        numeric = [
            x
            for x in values
            if isinstance(
                x,
                (int, float)
            )
        ]

        if numeric:
            return min(numeric)

    return None


# ============================================================
# SOURCE ORGANISM / TAXONOMY
# ============================================================

def extract_source_taxonomy(entity):

    names = []
    taxids = []
    lineage_names = []
    lineage_ids = []

    sources = entity.get(
        "rcsb_entity_source_organism",
        []
    )

    for source in sources:

        name = source.get(
            "ncbi_scientific_name"
        )

        taxid = source.get(
            "ncbi_taxonomy_id"
        )

        if name:
            names.append(name)

        if taxid is not None:
            taxids.append(taxid)

        lineage = source.get(
            "taxonomy_lineage",
            []
        )

        for node in lineage:

            if not isinstance(
                node,
                dict
            ):
                continue

            lineage_name = (
                node.get("name")
            )

            lineage_taxid = (
                node.get("id")
            )

            if lineage_name:
                lineage_names.append(
                    lineage_name
                )

            if lineage_taxid is not None:
                lineage_ids.append(
                    lineage_taxid
                )

    return {

        "source_organisms":
            unique_join(names),

        "source_taxids":
            unique_join(taxids),

        "taxonomy_lineage":
            unique_join(lineage_names),

        "taxonomy_lineage_taxids":
            unique_join(lineage_ids),
    }


# ============================================================
# ENTITY DESCRIPTION
# ============================================================

def extract_entity_description(entity):

    return nested_get(

        entity,

        [
            "rcsb_polymer_entity",
            "pdbx_description"
        ],

        ""
    )


# ============================================================
# ENTITY POLYMER TYPE
# ============================================================

def extract_polymer_type(entity):

    return nested_get(

        entity,

        [
            "entity_poly",
            "type"
        ],

        None
    )


# ============================================================
# ENTITY MASS
# ============================================================

def extract_entity_weight(entity):

    """
    RCSB polymer entity formula weight is in kDa.
    """

    return nested_get(

        entity,

        [
            "rcsb_polymer_entity",
            "formula_weight"
        ],

        None
    )


# ============================================================
# ENTITY CHAIN COUNTS
# ============================================================

def extract_entity_chain_ids(entity):

    identifiers = entity.get(
        "rcsb_polymer_entity_container_identifiers",
        {}
    )

    asym_ids = identifiers.get(
        "asym_ids",
        []
    )

    auth_asym_ids = identifiers.get(
        "auth_asym_ids",
        []
    )

    return (
        asym_ids,
        auth_asym_ids
    )


# ============================================================
# ENTRY ROW
# ============================================================

def make_entry_row(
    pdb_id,
    entry
):

    identifiers = entry.get(
        "rcsb_entry_container_identifiers",
        {}
    )

    assembly_ids = identifiers.get(
        "assembly_ids",
        []
    )

    entity_ids = identifiers.get(
        "polymer_entity_ids",
        []
    )

    info = entry.get(
        "rcsb_entry_info",
        {}
    )

    title = nested_get(
        entry,
        ["struct", "title"],
        ""
    )

    keyword = nested_get(
        entry,
        [
            "struct_keywords",
            "pdbx_keywords"
        ],
        ""
    )

    keyword_text = nested_get(
        entry,
        [
            "struct_keywords",
            "text"
        ],
        ""
    )

    return {

        "PDB_ID":
            pdb_id,

        "title":
            title,

        "structure_keyword":
            keyword,

        "structure_keyword_text":
            keyword_text,

        "experimental_method":
            extract_methods(entry),

        "resolution_A":
            extract_resolution(entry),

        "assembly_ids":
            unique_join(
                assembly_ids
            ),

        "n_assemblies":
            len(assembly_ids),

        "polymer_entity_ids":
            unique_join(
                entity_ids
            ),

        "n_polymer_entities":
            len(entity_ids),

        # ------------------------------------
        # ENTRY SIZE INFORMATION
        # ------------------------------------

        "deposited_polymer_monomer_count":
            info.get(
                "deposited_polymer_monomer_count"
            ),

        "deposited_atom_count":
            info.get(
                "deposited_atom_count"
            ),

        "deposited_hydrogen_atom_count":
            info.get(
                "deposited_hydrogen_atom_count"
            ),

        "polymer_entity_count":
            info.get(
                "polymer_entity_count"
            ),

        "polymer_entity_count_protein":
            info.get(
                "polymer_entity_count_protein"
            ),

        "polymer_entity_count_RNA":
            info.get(
                "polymer_entity_count_RNA"
            ),

        "polymer_entity_count_DNA":
            info.get(
                "polymer_entity_count_DNA"
            ),

        "polymer_entity_count_nucleic_acid":
            info.get(
                "polymer_entity_count_nucleic_acid"
            ),

        "nonpolymer_entity_count":
            info.get(
                "nonpolymer_entity_count"
            ),

        "branched_entity_count":
            info.get(
                "branched_entity_count"
            ),

        # ------------------------------------
        # RELEASE
        # ------------------------------------

        "release_date":
            nested_get(
                entry,
                [
                    "rcsb_accession_info",
                    "initial_release_date"
                ],
                None
            ),
    }


# ============================================================
# ASSEMBLY ROW
# ============================================================

def make_assembly_row(
    pdb_id,
    assembly_id,
    assembly
):

    info = assembly.get(
        "rcsb_assembly_info",
        {}
    )

    # --------------------------------------------------------
    # Symmetry can contain multiple records.
    # --------------------------------------------------------

    symmetry_records = assembly.get(
        "rcsb_struct_symmetry",
        []
    )

    symmetry_symbols = []
    symmetry_types = []
    symmetry_kinds = []

    for sym in symmetry_records:

        if not isinstance(
            sym,
            dict
        ):
            continue

        if sym.get("symbol"):
            symmetry_symbols.append(
                sym["symbol"]
            )

        if sym.get("type"):
            symmetry_types.append(
                sym["type"]
            )

        if sym.get("kind"):
            symmetry_kinds.append(
                sym["kind"]
            )

    # --------------------------------------------------------
    # Assembly author/software descriptions
    # --------------------------------------------------------

    assembly_meta = assembly.get(
        "pdbx_struct_assembly",
        {}
    )

    return {

        "PDB_ID":
            pdb_id,

        "assembly_id":
            assembly_id,

        # ------------------------------------
        # Biological assembly description
        # ------------------------------------

        "assembly_details":
            assembly_meta.get(
                "details"
            ),

        "assembly_method_details":
            assembly_meta.get(
                "method_details"
            ),

        "assembly_oligomeric_details":
            assembly_meta.get(
                "oligomeric_details"
            ),

        "assembly_oligomeric_count":
            assembly_meta.get(
                "oligomeric_count"
            ),

        # ------------------------------------
        # GLOBAL SYMMETRY
        # ------------------------------------

        "global_symmetry_symbol":
            unique_join(
                symmetry_symbols
            ),

        "global_symmetry_type":
            unique_join(
                symmetry_types
            ),

        "global_symmetry_kind":
            unique_join(
                symmetry_kinds
            ),

        # ------------------------------------
        # SIZE / STOICHIOMETRY
        # ------------------------------------

        "polymer_entity_instance_count":
            info.get(
                "polymer_entity_instance_count"
            ),

        "polymer_entity_instance_count_protein":
            info.get(
                "polymer_entity_instance_count_protein"
            ),

        "polymer_entity_instance_count_RNA":
            info.get(
                "polymer_entity_instance_count_RNA"
            ),

        "polymer_entity_instance_count_DNA":
            info.get(
                "polymer_entity_instance_count_DNA"
            ),

        "polymer_composition":
            info.get(
                "polymer_composition"
            ),

        "selected_polymer_entity_types":
            unique_join(
                info.get(
                    "selected_polymer_entity_types",
                    []
                )
            ),

        # ------------------------------------
        # MODELED RESIDUES / ATOMS
        # ------------------------------------

        "modeled_polymer_monomer_count":
            info.get(
                "modeled_polymer_monomer_count"
            ),

        "unmodeled_polymer_monomer_count":
            info.get(
                "unmodeled_polymer_monomer_count"
            ),

        "modeled_atom_count":
            info.get(
                "modeled_atom_count"
            ),

        "modeled_hydrogen_atom_count":
            info.get(
                "modeled_hydrogen_atom_count"
            ),

        # ------------------------------------
        # ASSEMBLY MOLECULAR WEIGHT
        # ------------------------------------

        "assembly_molecular_weight_kDa":
            info.get(
                "molecular_weight"
            ),

        # ------------------------------------
        # OTHER USEFUL COUNTS
        # ------------------------------------

        "atomic_coordinate_count":
            info.get(
                "atomic_coordinate_count"
            ),

        "polymer_entity_count":
            info.get(
                "polymer_entity_count"
            ),
    }


# ============================================================
# ENTITY ROW
# ============================================================

def make_entity_row(
    pdb_id,
    entity_id,
    entity
):

    taxonomy = (
        extract_source_taxonomy(
            entity
        )
    )

    asym_ids, auth_asym_ids = (
        extract_entity_chain_ids(
            entity
        )
    )

    entity_poly = entity.get(
        "entity_poly",
        {}
    )

    identifiers = entity.get(
        "rcsb_polymer_entity_container_identifiers",
        {}
    )

    return {

        "PDB_ID":
            pdb_id,

        "entity_id":
            entity_id,

        "description":
            extract_entity_description(
                entity
            ),

        "polymer_type":
            extract_polymer_type(
                entity
            ),

        "formula_weight_kDa":
            extract_entity_weight(
                entity
            ),

        # ------------------------------------
        # CHAINS
        # ------------------------------------

        "asym_ids":
            unique_join(
                asym_ids
            ),

        "auth_asym_ids":
            unique_join(
                auth_asym_ids
            ),

        "n_asym_chains":
            len(asym_ids),

        # ------------------------------------
        # SEQUENCE
        # ------------------------------------

        "sequence_length":
            len(
                entity_poly.get(
                    "pdbx_seq_one_letter_code_can",
                    ""
                )
                .replace("\n", "")
            ),

        # ------------------------------------
        # TAXONOMY
        # ------------------------------------

        "source_organisms":
            taxonomy[
                "source_organisms"
            ],

        "source_taxids":
            taxonomy[
                "source_taxids"
            ],

        "taxonomy_lineage":
            taxonomy[
                "taxonomy_lineage"
            ],

        "taxonomy_lineage_taxids":
            taxonomy[
                "taxonomy_lineage_taxids"
            ],

        # ------------------------------------
        # REFERENCE DATABASE IDs
        # ------------------------------------

        "uniprot_ids":
            unique_join(
                identifiers.get(
                    "uniprot_ids",
                    []
                )
            ),

        "reference_sequence_identifiers":
            str(
                identifiers.get(
                    "reference_sequence_identifiers",
                    ""
                )
            ),
    }


# ============================================================
# PROCESS ONE PDB ENTRY
# ============================================================

def process_entry(pdb_id):

    entry = get_entry(
        pdb_id
    )

    entry_row = make_entry_row(
        pdb_id,
        entry
    )

    identifiers = entry.get(
        "rcsb_entry_container_identifiers",
        {}
    )

    assembly_ids = identifiers.get(
        "assembly_ids",
        []
    )

    entity_ids = identifiers.get(
        "polymer_entity_ids",
        []
    )

    # --------------------------------------------------------
    # ASSEMBLIES
    # --------------------------------------------------------

    assembly_rows = []

    for assembly_id in assembly_ids:

        try:

            assembly = get_assembly(
                pdb_id,
                assembly_id
            )

            row = make_assembly_row(
                pdb_id,
                assembly_id,
                assembly
            )

            row["status"] = "SUCCESS"
            row["error"] = ""

        except Exception as e:

            row = {

                "PDB_ID":
                    pdb_id,

                "assembly_id":
                    assembly_id,

                "status":
                    "FAILED",

                "error":
                    str(e),
            }

        assembly_rows.append(
            row
        )

    # --------------------------------------------------------
    # POLYMER ENTITIES
    # --------------------------------------------------------

    entity_rows = []

    for entity_id in entity_ids:

        try:

            entity = get_polymer_entity(
                pdb_id,
                entity_id
            )

            row = make_entity_row(
                pdb_id,
                entity_id,
                entity
            )

            row["status"] = "SUCCESS"
            row["error"] = ""

        except Exception as e:

            row = {

                "PDB_ID":
                    pdb_id,

                "entity_id":
                    entity_id,

                "status":
                    "FAILED",

                "error":
                    str(e),
            }

        entity_rows.append(
            row
        )

    return (
        entry_row,
        assembly_rows,
        entity_rows
    )


# ============================================================
# MAIN
# ============================================================

def main():

    print(
        "Searching RCSB for "
        "Structure Keyword containing VIRUS..."
    )

    pdb_ids = (
        search_virus_entries()
    )

    print()
    print(
        f"Found {len(pdb_ids)} entries."
    )

    entry_rows = []
    assembly_rows = []
    entity_rows = []

    n = len(pdb_ids)

    for i, pdb_id in enumerate(
        pdb_ids,
        start=1
    ):

        print(
            f"[{i}/{n}] {pdb_id}"
        )

        try:

            (
                entry_row,
                assemblies,
                entities
            ) = process_entry(
                pdb_id
            )

            entry_row["status"] = (
                "SUCCESS"
            )

            entry_row["error"] = ""

            entry_rows.append(
                entry_row
            )

            assembly_rows.extend(
                assemblies
            )

            entity_rows.extend(
                entities
            )

        except Exception as e:

            print(
                f"    FAILED: {e}"
            )

            entry_rows.append({

                "PDB_ID":
                    pdb_id,

                "status":
                    "FAILED",

                "error":
                    str(e)
            })

        # ----------------------------------------------------
        # Save periodically so a long run isn't lost
        # ----------------------------------------------------

        if i % 100 == 0:

            pd.DataFrame(
                entry_rows
            ).to_csv(
                "rcsb_virus_entries.partial.csv",
                index=False
            )

            pd.DataFrame(
                assembly_rows
            ).to_csv(
                "rcsb_virus_assemblies.partial.csv",
                index=False
            )

            pd.DataFrame(
                entity_rows
            ).to_csv(
                "rcsb_virus_entities.partial.csv",
                index=False
            )

        time.sleep(
            SLEEP
        )

    # ========================================================
    # FINAL DATAFRAMES
    # ========================================================

    entries_df = pd.DataFrame(
        entry_rows
    )

    assemblies_df = pd.DataFrame(
        assembly_rows
    )

    entities_df = pd.DataFrame(
        entity_rows
    )

    # ========================================================
    # SAVE
    # ========================================================

    entries_df.to_csv(
        "rcsb_virus_entries.csv",
        index=False
    )

    assemblies_df.to_csv(
        "rcsb_virus_assemblies.csv",
        index=False
    )

    entities_df.to_csv(
        "rcsb_virus_entities.csv",
        index=False
    )

    print()
    print(
        "=" * 70
    )

    print(
        "FINISHED"
    )

    print(
        "=" * 70
    )

    print(
        f"Entries:    {len(entries_df)}"
    )

    print(
        f"Assemblies: {len(assemblies_df)}"
    )

    print(
        f"Entities:   {len(entities_df)}"
    )

    print()
    print(
        "Created:"
    )

    print(
        "  rcsb_virus_entries.csv"
    )

    print(
        "  rcsb_virus_assemblies.csv"
    )

    print(
        "  rcsb_virus_entities.csv"
    )


if __name__ == "__main__":

    main()
