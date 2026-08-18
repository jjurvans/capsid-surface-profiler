#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon Aug 17 15:39:14 2026

@author: jaanajurvansuu

Complete-virus surface analysis using RCSB biological assembly mmCIF.

Calculates:

    surface_area_nm2
    net_surface_charge_pH8
    surface_charge_density_pH8
    positive_surface_fraction
    negative_surface_fraction
    neutral_surface_fraction
    surface_charge_SD

    mean_surface_hydrophobicity
    hydrophobic_surface_fraction
    largest_hydrophobic_patch_nm2
    largest_hydrophobic_patch_fraction

Input:
    List of species + PDB IDs + particle shapes.

Output:
    virus_surface_results.csv
"""

from pathlib import Path

import requests
import numpy as np
import pandas as pd

from Bio.PDB import MMCIFParser
from Bio.PDB.SASA import ShrakeRupley
from scipy.spatial import cKDTree


# ============================================================
# USER SETTINGS
# ============================================================

PH = 8.0

# Minimum residue SASA to consider residue solvent-accessible
MIN_RESIDUE_SASA_A2 = 10.0

# We first calculate SASA, then determine which accessible
# residues belong to the OUTER virion surface.
#
# For spherical capsids, residues above this radial percentile
# are considered exterior candidates.
EXTERIOR_PERCENTILE = 55

# Residues within this distance are considered neighbors
# for hydrophobic patch calculations.
PATCH_DISTANCE_A = 8.0

# Small numerical charge cutoff
CHARGE_EPS = 0.05


# ============================================================
# VIRUSES
# ============================================================

CAPSID_FILE = "best_complete_capsids.csv"

capsids = pd.read_csv(CAPSID_FILE)

VIRUSES = (
    capsids[
        [
            "species",
            "pdb_id",
            "assembly_id",
            "shape"
        ]
    ]
    .to_dict(orient="records")
)

def load_viruses(capsid_file=CAPSID_FILE):

    df = pd.read_csv(capsid_file)

    viruses = []

    for _, row in df.iterrows():

        pdb_id = str(
            row["PDB_ID"]
        ).strip().upper()

        assembly_id = str(
            row.get("assembly_id", "1")
        ).strip()

        # ----------------------------------------
        # Species / source organism
        # ----------------------------------------

        species = row.get(
            "source_organisms",
            ""
        )

        if pd.isna(species) or not str(species).strip():

            species = row.get(
                "title",
                pdb_id
            )

        species = str(species).strip()

        # ----------------------------------------
        # Determine particle shape
        # ----------------------------------------

        symmetry_text = " ".join([
            str(
                row.get(
                    "global_symmetry_type",
                    ""
                )
            ),
            str(
                row.get(
                    "global_symmetry_symbol",
                    ""
                )
            ),
            str(
                row.get(
                    "global_symmetry_kind",
                    ""
                )
            ),
        ]).lower()

        if "icosa" in symmetry_text:

            shape = "sphere"

        elif "helical" in symmetry_text:

            shape = "rod"

        else:

            # Do not silently guess
            shape = "unknown"

        viruses.append({

            "species":
                species,

            "pdb_id":
                pdb_id,

            "assembly_id":
                assembly_id,

            "shape":
                shape,

            "resolution_A":
                row.get(
                    "resolution_A",
                    np.nan
                ),

            "particle_score":
                row.get(
                    "particle_score",
                    np.nan
                ),
        })

    return viruses


VIRUSES = load_viruses()


print(
    f"Loaded {len(VIRUSES)} "
    f"capsid structures."
)

for virus in VIRUSES[:10]:

    print(
        virus
    )

# ============================================================
# KYTE-DOOLITTLE HYDROPHOBICITY
# ============================================================

KD = {

    "ILE": 4.5,
    "VAL": 4.2,
    "LEU": 3.8,
    "PHE": 2.8,
    "CYS": 2.5,
    "MET": 1.9,
    "ALA": 1.8,

    "GLY": -0.4,
    "THR": -0.7,
    "SER": -0.8,
    "TRP": -0.9,
    "TYR": -1.3,
    "PRO": -1.6,

    "HIS": -3.2,
    "GLU": -3.5,
    "GLN": -3.5,
    "ASP": -3.5,
    "ASN": -3.5,
    "LYS": -3.9,
    "ARG": -4.5,
}


HYDROPHOBIC = {
    aa
    for aa, value in KD.items()
    if value > 0
}


# ============================================================
# STANDARD SIDE-CHAIN pKa VALUES
#
# First-pass approximation.
# ============================================================

PKA = {

    "ASP": 3.9,
    "GLU": 4.1,
    "HIS": 6.0,
    "CYS": 8.3,
    "TYR": 10.1,
    "LYS": 10.5,
    "ARG": 12.5,
}


ACIDIC = {
    "ASP",
    "GLU",
    "CYS",
    "TYR",
}


BASIC = {
    "HIS",
    "LYS",
    "ARG",
}


# ============================================================
# DOWNLOAD BIOLOGICAL ASSEMBLY mmCIF
# ============================================================

def download_assembly(
    pdb_id,
    output_dir="assemblies",
    assembly=1
):

    pdb_id = pdb_id.upper()

    output_dir = Path(output_dir)

    output_dir.mkdir(
        parents=True,
        exist_ok=True
    )

    output_file = (
        output_dir
        / f"{pdb_id}-assembly{assembly}.cif"
    )

    if output_file.exists():

        print(
            f"Using existing assembly: "
            f"{output_file}"
        )

        return output_file

    url = (
        "https://files.rcsb.org/download/"
        f"{pdb_id.lower()}-assembly{assembly}.cif"
    )

    print(
        f"Downloading {pdb_id} "
        f"biological assembly {assembly}"
    )

    response = requests.get(
        url,
        timeout=180
    )

    if response.status_code != 200:

        raise RuntimeError(
            f"Could not download biological "
            f"assembly for {pdb_id}. "
            f"HTTP {response.status_code}"
        )

    output_file.write_bytes(
        response.content
    )

    print(
        f"Downloaded: {output_file}"
    )

    return output_file


# ============================================================
# READ mmCIF
# ============================================================

def read_structure(cif_file):

    parser = MMCIFParser(
        QUIET=True
    )

    structure = parser.get_structure(
        Path(cif_file).stem,
        str(cif_file)
    )

    return structure


# ============================================================
# CALCULATE SASA
# ============================================================

def calculate_sasa(structure):

    """
    Adds .sasa to atoms and residues.

    Probe radius defaults to approximately
    water-sized probe in Biopython.
    """

    sr = ShrakeRupley(
        probe_radius=1.4,
        n_points=100
    )

    sr.compute(
        structure,
        level="R"
    )


# ============================================================
# RESIDUE COORDINATE
# ============================================================

def representative_coordinate(
    residue
):

    """
    CA coordinate if present,
    otherwise centroid of heavy atoms.
    """

    if "CA" in residue:

        return np.asarray(
            residue["CA"].coord,
            dtype=float
        )

    coords = []

    for atom in residue:

        if atom.element == "H":
            continue

        coords.append(
            np.asarray(
                atom.coord,
                dtype=float
            )
        )

    if not coords:

        return None

    return np.mean(
        coords,
        axis=0
    )


# ============================================================
# BUILD RESIDUE TABLE
# ============================================================

def build_residue_table(
    structure
):

    rows = []

    for model in structure:

        for chain in model:

            for residue in chain:

                resname = (
                    residue.resname
                    .strip()
                    .upper()
                )

                if resname not in KD:
                    continue

                coord = (
                    representative_coordinate(
                        residue
                    )
                )

                if coord is None:
                    continue

                sasa = getattr(
                    residue,
                    "sasa",
                    np.nan
                )

                rows.append({

                    "model":
                        model.id,

                    "chain":
                        chain.id,

                    "resnum":
                        residue.id[1],

                    "icode":
                        residue.id[2].strip(),

                    "resname":
                        resname,

                    "x":
                        coord[0],

                    "y":
                        coord[1],

                    "z":
                        coord[2],

                    "sasa_A2":
                        sasa,

                    "hydrophobicity":
                        KD[resname],

                    "hydrophobic":
                        resname
                        in HYDROPHOBIC,
                })

    df = pd.DataFrame(
        rows
    )

    if df.empty:

        raise RuntimeError(
            "No amino-acid residues found."
        )

    return df


# ============================================================
# DETERMINE OUTER SURFACE
# ============================================================

def classify_exterior(
    df,
    shape="sphere"
):

    # First require actual solvent exposure

    exposed = df[
        df["sasa_A2"]
        >= MIN_RESIDUE_SASA_A2
    ].copy()

    if exposed.empty:

        raise RuntimeError(
            "No solvent-accessible residues found."
        )

    coords = exposed[
        ["x", "y", "z"]
    ].to_numpy()

    center = coords.mean(
        axis=0
    )

    centered = (
        coords
        - center
    )

    # --------------------------------------------------------
    # Approximately spherical / icosahedral virus
    # --------------------------------------------------------

    if shape == "sphere":

        distance = np.linalg.norm(
            centered,
            axis=1
        )

    # --------------------------------------------------------
    # Rod-shaped virus
    # --------------------------------------------------------

    elif shape == "rod":

        covariance = np.cov(
            centered.T
        )

        eigvals, eigvecs = (
            np.linalg.eigh(
                covariance
            )
        )

        long_axis = (
            eigvecs[
                :,
                np.argmax(
                    eigvals
                )
            ]
        )

        axial_projection = (
            centered
            @ long_axis
        )

        axial_vectors = (
            np.outer(
                axial_projection,
                long_axis
            )
        )

        radial_vectors = (
            centered
            - axial_vectors
        )

        distance = np.linalg.norm(
            radial_vectors,
            axis=1
        )

    else:

        raise ValueError(
            "shape must be "
            "'sphere' or 'rod'"
        )

    exposed[
        "surface_distance_A"
    ] = distance

    threshold = np.percentile(
        distance,
        EXTERIOR_PERCENTILE
    )

    exterior = exposed[
        exposed["surface_distance_A"]
        >= threshold
    ].copy()

    return exterior


# ============================================================
# pH-DEPENDENT RESIDUE CHARGE
# ============================================================

def residue_charge(
    resname,
    ph=PH
):

    """
    Henderson-Hasselbalch approximation.

    Acidic groups:
        charge approaches -1 above pKa.

    Basic groups:
        charge approaches +1 below pKa.

    This is NOT yet PROPKA/APBS electrostatics.
    """

    if resname in ACIDIC:

        pka = PKA[resname]

        fraction_deprotonated = (
            1.0
            /
            (
                1.0
                + 10.0 ** (
                    pka - ph
                )
            )
        )

        return (
            -fraction_deprotonated
        )

    if resname in BASIC:

        pka = PKA[resname]

        fraction_protonated = (
            1.0
            /
            (
                1.0
                + 10.0 ** (
                    ph - pka
                )
            )
        )

        return (
            fraction_protonated
        )

    return 0.0


# ============================================================
# HYDROPHOBIC PATCH
# ============================================================

def largest_hydrophobic_patch(
    exterior
):

    hydro = exterior[
        exterior["hydrophobic"]
    ].copy()

    if hydro.empty:

        return (
            0.0,
            0
        )

    coords = hydro[
        ["x", "y", "z"]
    ].to_numpy()

    tree = cKDTree(
        coords
    )

    neighbors = (
        tree.query_ball_tree(
            tree,
            r=PATCH_DISTANCE_A
        )
    )

    visited = set()

    largest_area_A2 = 0.0
    largest_n = 0

    for start in range(
        len(hydro)
    ):

        if start in visited:
            continue

        stack = [start]

        visited.add(
            start
        )

        component = []

        while stack:

            current = stack.pop()

            component.append(
                current
            )

            for neighbor in (
                neighbors[current]
            ):

                if neighbor not in visited:

                    visited.add(
                        neighbor
                    )

                    stack.append(
                        neighbor
                    )

        area = (
            hydro
            .iloc[component]
            ["sasa_A2"]
            .sum()
        )

        if area > largest_area_A2:

            largest_area_A2 = area

            largest_n = (
                len(component)
            )

    return (
        largest_area_A2 / 100.0,
        largest_n
    )


# ============================================================
# CALCULATE SURFACE DESCRIPTORS
# ============================================================

def calculate_descriptors(
    exterior,
    ph=PH
):

    exterior = (
        exterior.copy()
    )

    # Å² -> nm²

    exterior[
        "sasa_nm2"
    ] = (
        exterior[
            "sasa_A2"
        ]
        / 100.0
    )

    total_area = (
        exterior[
            "sasa_nm2"
        ]
        .sum()
    )

    # ========================================================
    # CHARGE
    # ========================================================

    exterior[
        "charge_e"
    ] = (

        exterior[
            "resname"
        ]
        .apply(
            lambda x:
            residue_charge(
                x,
                ph
            )
        )
    )

    net_charge = (
        exterior[
            "charge_e"
        ]
        .sum()
    )

    charge_density = (
        net_charge
        /
        total_area
    )

    positive = (
        exterior[
            "charge_e"
        ]
        > CHARGE_EPS
    )

    negative = (
        exterior[
            "charge_e"
        ]
        < -CHARGE_EPS
    )

    neutral = ~(
        positive
        |
        negative
    )

    positive_fraction = (

        exterior.loc[
            positive,
            "sasa_nm2"
        ].sum()

        /
        total_area
    )

    negative_fraction = (

        exterior.loc[
            negative,
            "sasa_nm2"
        ].sum()

        /
        total_area
    )

    neutral_fraction = (

        exterior.loc[
            neutral,
            "sasa_nm2"
        ].sum()

        /
        total_area
    )

    # ----------------------------------------
    # Local residue charge density
    # ----------------------------------------

    exterior[
        "local_charge_density"
    ] = (

        exterior[
            "charge_e"
        ]

        /
        exterior[
            "sasa_nm2"
        ]
    )

    weighted_charge_mean = (
        np.average(

            exterior[
                "local_charge_density"
            ],

            weights=exterior[
                "sasa_nm2"
            ]
        )
    )

    weighted_charge_variance = (
        np.average(

            (
                exterior[
                    "local_charge_density"
                ]
                - weighted_charge_mean
            ) ** 2,

            weights=exterior[
                "sasa_nm2"
            ]
        )
    )

    charge_sd = (
        np.sqrt(
            weighted_charge_variance
        )
    )

    # ========================================================
    # HYDROPHOBICITY
    # ========================================================

    mean_hydrophobicity = (

        (
            exterior[
                "hydrophobicity"
            ]
            *
            exterior[
                "sasa_nm2"
            ]
        ).sum()

        /
        total_area
    )

    hydrophobic_area = (

        exterior.loc[
            exterior["hydrophobic"],
            "sasa_nm2"
        ].sum()
    )

    hydrophobic_fraction = (
        hydrophobic_area
        /
        total_area
    )

    (
        largest_patch_nm2,
        largest_patch_residues
    ) = largest_hydrophobic_patch(
        exterior
    )

    largest_patch_fraction = (
        largest_patch_nm2
        /
        total_area
    )

    # ========================================================
    # RESULTS
    # ========================================================

    return {

        "surface_area_nm2":
            total_area,

        "net_surface_charge_pH8":
            net_charge,

        "surface_charge_density_pH8":
            charge_density,

        "positive_surface_fraction":
            positive_fraction,

        "negative_surface_fraction":
            negative_fraction,

        "neutral_surface_fraction":
            neutral_fraction,

        "surface_charge_SD":
            charge_sd,

        "mean_surface_hydrophobicity":
            mean_hydrophobicity,

        "hydrophobic_surface_fraction":
            hydrophobic_fraction,

        "largest_hydrophobic_patch_nm2":
            largest_patch_nm2,

        "largest_hydrophobic_patch_fraction":
            largest_patch_fraction,

        "largest_hydrophobic_patch_residues":
            largest_patch_residues,

        "n_exterior_residues":
            len(exterior),
    }


# ============================================================
# PROCESS ONE VIRUS
# ============================================================

def process_virus(
    species,
    pdb_id,
    assembly_id,
    shape
):

    print()
    print(
        "=" * 72
    )

    print(species)
    print(
        f"PDB: {pdb_id}"
    )
    print(
        f"Shape: {shape}"
    )

    print(
        "=" * 72
    )

    # ----------------------------------------
    # Download COMPLETE biological assembly
    # ----------------------------------------

    cif_file = download_assembly(
         pdb_id,
         assembly=assembly_id
    )

    # ----------------------------------------
    # Read mmCIF
    # ----------------------------------------

    print(
        "Reading complete assembly..."
    )

    structure = (
        read_structure(
            cif_file
        )
    )

    # ----------------------------------------
    # SASA
    # ----------------------------------------

    print(
        "Calculating SASA..."
    )

    calculate_sasa(
        structure
    )

    # ----------------------------------------
    # Residue table
    # ----------------------------------------

    print(
        "Building residue table..."
    )

    residue_df = (
        build_residue_table(
            structure
        )
    )

    print(
        f"Total amino-acid residues: "
        f"{len(residue_df):,}"
    )

    # ----------------------------------------
    # Exterior surface
    # ----------------------------------------

    print(
        "Identifying exterior surface..."
    )

    exterior = (
        classify_exterior(
            residue_df,
            shape=shape
        )
    )

    print(
        f"Exterior residues: "
        f"{len(exterior):,}"
    )

    # ----------------------------------------
    # Surface descriptors
    # ----------------------------------------

    print(
        "Calculating descriptors..."
    )

    results = (
        calculate_descriptors(
            exterior,
            ph=PH
        )
    )

    # ----------------------------------------
    # Metadata
    # ----------------------------------------

    results.update({

        "species":
            species,

        "PDB_ID":
            pdb_id.upper(),

        "shape":
            shape,

        "pH":
            PH,

        "structure_file":
            str(cif_file),

        "status":
            "SUCCESS",

        "error":
            "",
    })

    # ----------------------------------------
    # Save residue-level results
    # ----------------------------------------

    output_dir = Path(
        "surface_residues"
    )

    output_dir.mkdir(
        parents=True,
        exist_ok=True
    )

    exterior.to_csv(

        output_dir
        /
        f"{pdb_id.upper()}_exterior.csv",

        index=False
    )

    return results


# ============================================================
# MAIN
# ============================================================

def main():

    results = []

    for virus in VIRUSES:

        try:

            result = process_virus(

                species=virus[
                    "species"
                ],

                pdb_id=virus[
                    "pdb_id"
                ],
                
                assembly_id=virus[
                    "assembly_id"
                ],

                shape=virus[
                    "shape"
                ],
            )

            print(
                "SUCCESS"
            )

        except Exception as error:

            print()
            print(
                "FAILED:"
            )
            print(error)

            result = {

                "species":
                    virus[
                        "species"
                    ],

                "PDB_ID":
                    virus[
                        "pdb_id"
                    ],

                "shape":
                    virus[
                        "shape"
                    ],

                "pH":
                    PH,

                "status":
                    "FAILED",

                "error":
                    str(error),
            }

        results.append(
            result
        )

    # --------------------------------------------------------
    # Combined table
    # --------------------------------------------------------

    results_df = pd.DataFrame(
        results
    )

    preferred = [

        "species",
        "PDB_ID",
        "shape",
        "pH",
        "status",

        "surface_area_nm2",

        "net_surface_charge_pH8",

        "surface_charge_density_pH8",

        "positive_surface_fraction",

        "negative_surface_fraction",

        "neutral_surface_fraction",

        "surface_charge_SD",

        "mean_surface_hydrophobicity",

        "hydrophobic_surface_fraction",

        "largest_hydrophobic_patch_nm2",

        "largest_hydrophobic_patch_fraction",

        "largest_hydrophobic_patch_residues",

        "n_exterior_residues",

        "structure_file",

        "error",
    ]

    columns = [

        column
        for column in preferred
        if column in results_df.columns
    ]

    remainder = [

        column
        for column in results_df.columns
        if column not in columns
    ]

    results_df = (
        results_df[
            columns
            + remainder
        ]
    )

    results_df.to_csv(
        "virus_surface_results.csv",
        index=False
    )

    print()
    print(
        "=" * 72
    )

    print(
        "FINAL RESULTS"
    )

    print(
        "=" * 72
    )

    print(

        results_df[
            [
                "species",
                "PDB_ID",
                "status",
            ]
        ].to_string(
            index=False
        )
    )

    print()
    print(
        "Saved:"
        "\nvirus_surface_results.csv"
    )


if __name__ == "__main__":

    main()
