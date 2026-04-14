# Chai-1 GH3 Oligosaccharide Docking

Structure prediction and ligand docking of oligosaccharides into glycosyl hydrolase family 3 (GH3) enzymes using [Chai-1](https://github.com/chaidiscovery/chai-lab), run as a SLURM array job on the UC Davis HIVE cluster.

Each run co-folds a GH3 protein with a free oligosaccharide, guided by pocket restraints that anchor the glycan near the two catalytic residues (Glu nucleophile + Asp acid/base).

---

## Repository structure

```
chai_gh3_docking/
├── parse_gh_info.py       # Parses GH_oligo_info.txt; defines glycan CCD strings
├── prepare_inputs.py      # Generates FASTA + restraints files for every GH–oligo pair
├── run_chai_inference.py  # Chai-1 inference wrapper (called by SLURM)
├── submit_array.sh        # SLURM array job script
└── example/
    └── GH_oligo_info.txt  # Example input file showing expected format
```

---

## Inputs

### 1. `GH_oligo_info.txt`

Plain-text file with three sections (order and blank lines between sections flexible):

```
GH - oligo pairs:
39 - CL3, CR3, H2B, H3B, XY3
41 - CL3, CR3, H2B, H3B, XY3
B3 - CL3, CR3, H2B, H3B

[optional free-text lines describing the family, ignored by parser]

39 - 174 822
41 - 409 220
B3 - 488 263

CL3 = 3 glucose units beta 1-4
CR3 = 3 glucose units beta 1-3
H2B = 2 glucose beta 1-4 + xylose alpha 1-6 on reducing end
```

**Pairs section** — `<GH3_ID> - <OLIGO>, <OLIGO>, ...`  
**Positions section** — `<GH3_ID> - <GLU_position> <ASP_position>` (1-based residue indices)  
**Descriptions** — any other lines; read by humans, ignored by the parser.

Enzyme IDs must match the filenames in your sequences folder (case-sensitive). The same ID is used as the sequence filename stem and as the label in all output files.

### 2. Sequences folder

One file per enzyme, either format:

| Format | Filename | Notes |
|--------|----------|-------|
| AlphaFold3 / Chai JSON | `<id>.json` | `{"sequences": [{"protein": {"sequence": "..."}}]}` |
| FASTA | `<id>.fasta` | Single protein sequence, standard format |

JSON is checked first; FASTA is the fallback. IDs are case-sensitive and must match `GH_oligo_info.txt` exactly.

---

## Oligosaccharide library

Glycan structures are defined in `parse_gh_info.py` using Chai-1's CCD-code glycan notation. The five oligos currently supported:

| Name | Structure | Chai glycan string |
|------|-----------|-------------------|
| CL3 | cellotriose — Glc-β1,4-Glc-β1,4-Glc | `BGC(4-1 BGC(4-1 BGC))` |
| CR3 | laminariose — Glc-β1,3-Glc-β1,3-Glc | `BGC(3-1 BGC(3-1 BGC))` |
| XY3 | xylotriose — Xyl-β1,4-Xyl-β1,4-Xyl | `XYS(4-1 XYS(4-1 XYS))` |
| H2B | 2x Glc-β1,4 + Xyl-α1,6 on reducing end | `BGC(4-1 BGC(6-1 XYP))` |
| H3B | Xyl-α1,6 on non-reducing end + 3x Glc-β1,4 | `BGC(6-1 XYP)(4-1 BGC(4-1 BGC))` |

CCD codes: `BGC` = β-D-glucopyranose, `XYS` = β-D-xylopyranose, `XYP` = α-D-xylopyranose.

**To add a new oligosaccharide:** add an entry to the `OLIGO_GLYCAN_STRINGS` dict in `parse_gh_info.py` and use its key name in `GH_oligo_info.txt`. See the [Chai-1 glycan docs](https://github.com/chaidiscovery/chai-lab/blob/main/examples/covalent%20bonds/bonds.md) for bond syntax.

---

## How to run on HIVE

### 1. Copy repository to quobyte

```bash
cp -r chai_gh3_docking /quobyte/jbsiegelgrp/<username>/path/to/
```

### 2. Set `BASE_DIR` in `submit_array.sh`

Edit line 30 of `submit_array.sh`:

```bash
BASE_DIR="/quobyte/jbsiegelgrp/<username>/path/to/chai_gh3_docking"
```

### 3. Generate input files

Run `prepare_inputs.py` on the login node (fast, no GPU needed):

```bash
cd /quobyte/jbsiegelgrp/<username>/path/to/chai_gh3_docking

python prepare_inputs.py \
    --info     /path/to/GH_oligo_info.txt \
    --seqs_dir /path/to/seqs/ \
    --out_dir  inputs/
```

This creates `inputs/<GH3>_<OLIGO>.fasta` and `inputs/<GH3>_<OLIGO>.restraints` for every pair, plus `job_list.txt`.

Update the `--array` upper bound in `submit_array.sh` to match the total printed (N pairs → `0-(N-1)`).

### 4. Submit the array

```bash
sbatch submit_array.sh
```

Monitor with:

```bash
squeue -u $USER
```

### 5. Outputs

Each pair writes to `outputs/<GH3>_<OLIGO>/`, containing Chai-1's standard output:
- `pred.model_idx_0.cif` … `pred.model_idx_4.cif` — five ranked structure models
- `scores.model_idx_*.npz` — pTM, ipTM, pLDDT, clash scores per model

---

## Restraint design

Chai-1 **pocket restraints** are used: any atom of the glycan (chain B) must fall within 8 Å of the specified residue in the protein (chain A). Two restraints are applied per pair — one to the catalytic Glu and one to the catalytic Asp — so the oligo is guided into the active site without fixing which sugar atom contacts which residue.

```
chainA, res_idxA, chainB, res_idxB, connection_type, confidence, min_dist, max_dist
B,      ,         A,       E174,     pocket,           1.0,        0.0,      8.0
B,      ,         A,       D822,     pocket,           1.0,        0.0,      8.0
```

The distance cutoff (8 Å) is intentionally permissive for initial docking. If you have a known reference pose you can tighten this or switch to `contact` restraints with explicit atom indices — see the [Chai-1 restraints docs](https://github.com/chaidiscovery/chai-lab/blob/main/examples/restraints/chai_cst.md).

---

## Conda environment note

The SLURM script uses:

```bash
module load cuda/12.6.2
eval "$($CONDA_EXE shell.bash hook)"
conda activate /quobyte/jbsiegelgrp/software/envs/chai
```

`module load conda/latest` is intentionally omitted — it fails if `CONDA_EXE` is already set by the login environment (a common HIVE configuration). The Chai conda environment path follows the Siegel Lab shared software convention.

---

## Caveats

- **CCD code support** — Chai uses RDKit to parse CCD codes. `BGC`, `XYS`, and `XYP` are valid PDB codes and should parse, but are not explicitly listed in Chai's own examples. If a job fails immediately with an RDKit error, check the CCD code.
- **Linkage stereochemistry** — Chai's bond syntax sets atom connectivity; the anomeric configuration (α/β) is determined by the CCD ring conformer. Verify glycosidic φ/ψ angles in the output structures.
- **MSA** — by default `run_chai_inference.py` uses the ColabFold MSA server for the protein chain. This requires outbound internet from the compute node. If unavailable, pass `--msa_dir <path>` with pre-computed MSAs instead.
- **Five models per run** — Chai generates 5 ranked predictions. Ranking is by aggregate score; also check ipTM for the glycan–protein interface specifically.
- **H3B topology** — the branched non-reducing end xylose (`BGC(6-1 XYP)(4-1 BGC(4-1 BGC))`) should be visually verified in the output CIF to confirm the topology was parsed correctly.
