# capsid-surface-profiler
Python pipeline for identifying complete viral capsids from RCSB PDB and quantifying their surface physicochemical properties.

<img width="1773" height="677" alt="CapsidSurface" src="https://github.com/user-attachments/assets/67afb8e4-d5c7-407d-916f-f5a159ed5d84" />


### 1. `Fetch_rcsb_viruses.py`

Searches RCSB PDB for experimental structures with the structure keyword `VIRUS` and retrieves entry-, biological assembly-, and polymer entity-level metadata.

**Input:** Data are retrieved from the RCSB APIs.

**Outputs:**
- `rcsb_virus_entries.csv` — general PDB metadata, method, resolution, residue counts, etc.
- `rcsb_virus_assemblies.csv` — biological assembly, symmetry, stoichiometry, molecular weight, modeled residues, etc.
- `rcsb_virus_entities.csv` — polymer descriptions, source organisms, taxonomy, sequences, etc.

### 2. `Filter_capsids.py`

Filters the RCSB results to identify likely complete viral particles.

The script:
- removes likely bacteriophages and archaeal viruses;
- identifies capsid/coat proteins;
- removes structures containing antibodies, receptors, nanobodies, or similar bound proteins;
- evaluates particle completeness using symmetry, stoichiometry, modeled residue count, molecular weight, and capsid annotations;
- classifies structures as `COMPLETE_PARTICLE`, `UNCERTAIN`, or `NOT_COMPLETE_PARTICLE`;
- assigns `sphere`, `rod`, or `unknown` geometry;
- selects one best complete structure per virus.

**Inputs:**
- `rcsb_virus_entries.csv`
- `rcsb_virus_assemblies.csv`
- `rcsb_virus_entities.csv`

**Main output:**

`best_complete_capsids.csv` — one selected complete biological assembly per virus.

Additional CSV files contain all, uncertain, and rejected structures for inspection.

> **Note:** Envelope status is not currently filtered at this stage.

### 3. `Capsid_surface.py`

Downloads the selected biological assemblies in mmCIF format and calculates physicochemical properties of the external capsid surface.

**Input:**

`best_complete_capsids.csv`

**Output:**

`virus_surface_results.csv`

Calculated properties include:
- surface area (nm²);
- net surface charge;
- surface charge density;
- positive and negative surface fractions;
- surface-charge heterogeneity;
- mean surface hydrophobicity;
- hydrophobic surface fraction;
- largest hydrophobic patch.

### Adjustable parameters

The main surface-analysis parameters are:

    PH = 8.0
    MIN_RESIDUE_SASA_A2 = 10.0
    EXTERIOR_PERCENTILE = 55
    PATCH_DISTANCE_A = 8.0
    CHARGE_EPS = 0.05

- `PH` — pH used for charge calculations.
- `MIN_RESIDUE_SASA_A2` — minimum solvent-accessible area for a residue to be considered exposed.
- `EXTERIOR_PERCENTILE` — threshold used to distinguish the external from internal capsid surface.
- `PATCH_DISTANCE_A` — distance cutoff used to define connected hydrophobic patches.
- `CHARGE_EPS` — threshold for classifying surface charge as positive, negative, or neutral.

Filtering thresholds and keyword lists in `02_filter_capsids.py` can also be modified if different particle-selection criteria are required.

---
### Contact

This repository is maintained by Jaana Jurvansuu, PhD, Adjunct Professor, Tampere University, AIvoa — Applied AI and Modelling for Biological Sciences.  

For collaboration or implementation enquiries, please connect via [LinkedIn](https://www.linkedin.com/in/jaanajurvansuu/).

### **Note**

The original scripts were generated with assistance from ChatGPT (OpenAI) and has been subsequently reviewed, modified, and tested by the repository author.
