# GAME Agarwal MPRA Joint Library Evaluator

Agarwal et al. (https://www.nature.com/articles/s41586-024-08430-9) MPRA evaluator first requests log-scale predictions for ~56k probes across WTC11, K562, and HepG2 cells. It then calculates Pearson correlations between predicted and measured expression $(\log_2(rna/dna))$. It also assesses cell-type specificity by correlating predicted vs. observed expression differences.

## Important Links

- Main GAME Repository: [de-Boer-Lab/Genomic-API-for-Model-Evaluation](https://github.com/de-Boer-Lab/Genomic-API-for-Model-Evaluation)
- GAME Documentation: [ReadTheDocs](https://genomic-api-for-model-evaluation-documentation.readthedocs.io)
- Pre-built Evaluator container image and data: [Hugging Face](https://huggingface.co/datasets/deBoerLab/agarwal-jointLibrary-evaluator-GAME)
- List of all [GAME Modules](https://github.com/de-Boer-Lab/GAME_modules)

---

## How It Works

The evaluator:

1. Loads the measured MPRA sequences from `56k_measured_final_sequence_file.xlsx` and the plasmid backbone from `upstream_downstream_backbone.txt`
2. Creates JSON to send to Predictor
3. Negotiates serialization format (JSON or MsgPack) with the Predictor
4. POSTs all sequences to the predictor's `/predict` endpoint in a single request, across three prediction tasks (WTC11, K562, HepG2)
5. Checks that each task's predictions are for exactly the sequences that were sent, then computes Pearson *r* between predicted expression (log scale) and measured log₂(RNA/DNA) values for each cell type
6. Computes cell-type specificity metrics across all three cell-type pairs
7. Saves raw predictions and a final evaluation summary CSV

Additional details about the Evaluator's data and the sequence file used can be found in the evaluator_data folder.
---

### Run Evaluator using Apptainer container

Download the container and evaluator data from Hugging Face (see [Important Links](#important-links) above), then run:

```bash
apptainer run --containall \
  -B /absolute/path/to/evaluator_data:/evaluator_data \
  -B /absolute/path/to/predictions:/predictions \
  agarwal_evaluator.sif <predictor_ip> <predictor_port> /predictions
```

---

## Arguments

| Argument | Description |
|---|---|
| `predictor_ip` | IP address or hostname of the predictor server |
| `predictor_port` | Port the predictor is listening on |
| `output_dir` | Directory where prediction JSONs and metric CSVs are written |

---

## Request Structure

A single POST request is sent containing all ~56,000 sequences. The backbone upstream/downstream flanking sequences and the promoter coordinates (used as `prediction_ranges`) are read from `upstream_downstream_backbone.txt`.

Each request payload follows this structure:

```json
{
  "readout": "point",
  "prediction_tasks": [
    {
      "name": "agarwal_joint_lib_wtc11",
      "type": "expression",
      "cell_type": "induced pluripotent stem cells (iPS cells; WTC11)",
      "scale": "log",
      "species": "homo_sapiens"
    },
    {
      "name": "agarwal_joint_lib_k562",
      "type": "expression",
      "cell_type": "lymphoblasts (K562)",
      "scale": "log",
      "species": "homo_sapiens"
    },
    {
      "name": "agarwal_joint_lib_hepg2",
      "type": "expression",
      "cell_type": "human hepatocytes (HepG2)",
      "scale": "log",
      "species": "homo_sapiens"
    }
  ],
  "upstream_seq": "<plasmid upstream flanking sequence>",
  "downstream_seq": "<plasmid downstream flanking sequence>",
  "sequences": {
    "<seq_id>": "<200 nt sequence>",
    ...
  },
  "prediction_ranges": {
    "<seq_id>": [start, end],
    ...
  }
}
```

**Sequence structure:** Each sequence is 200nt long and corresponds to the MPRA probes. The `prediction_ranges` coordinates correspond to the EGFP reporter gene within the full construct (see *Prediction ranges* below), as defined in `upstream_downstream_backbone.txt`, and are shared across all sequences.

**Prediction ranges:** Ranges are 0-indexed and half-open (`start` is inclusive and `end` is exclusive), like Python slicing. They are positions in the full construct, i.e. the sequence after the upstream backbone and downstream backbone are added around the 200 nt probe. The shared range `[3147, 3867]` is exactly the 720 bp EGFP reporter gene, from its start codon to the end of its stop codon.

---

## Outputs

All outputs are written to `output_dir`:

| File | Description |
|---|---|
| `agarwal_2025_joint_lib_<timestamp>_predictions_from_<predictor_name>.json` | Raw predictions returned by the predictor |
| `evaluation_summary_agarwal_2025_joint_lib_<timestamp>.csv` | Pearson *r* per cell type and cell-type specificity metrics, appended across runs |

**Metrics computed:**

The measurements for each probe are stored in `56k_measured_file.xlsx` in the `evaluator_data` directory.

- **Pearson *r*** — predicted vs. measured log₂(RNA/DNA) for each of the three cell types (WTC11, K562, HepG2)
- **Cell-type specificity** — Pearson *r* of predicted vs. measured differential expression across all three cell-type pairs:
  - HepG2 vs. WTC11
  - HepG2 vs. K562
  - WTC11 vs. K562

### Scoring rules

**Complete predictions are required.** The Evaluator sends a fixed set of sequences, and the Predictor (or the Predictor Distributor) must return a prediction for every one of them. The Evaluator never chooses which sequences to score: a task is scored only if its `predictions` hold exactly the sequence IDs that were sent, with no missing, extra or different IDs. This stops a Predictor from predicting only the sequences it does well on, or from adding made-up IDs to keep the count right, to get a better score.

The summary CSV always has a row for each of the six metrics per run: a Pearson *r* for each of the three cell types and for each of the three cell-type pairs. The `value` column holds:

| Value | When |
|---|---|
| a number | The metric was calculated. |
| `0.0` | The Predictor returned valid predictions, but the result is zero or undefined because the data do not vary: constant (zero-variance) predictions, or identical predictions for the two cell types of a pair. |
| `"NaN"` | The metric could not be calculated because of a protocol failure: the Predictor returned an error for the task (e.g. `prediction_request_failed` or `upstream_dependency_failed`), the task is missing from the response, its predictions are not for exactly the sequences that were sent, a prediction value is not a finite number (e.g. `null`), its scale is not the requested `log`, or the Predictor returned an HTTP error. |

A cell-type pair is `"NaN"` if either of its two tasks is. The tasks that did succeed are still scored (a prediction value that is not a finite number, e.g. `null`, is the exception: it makes all three pairs `"NaN"`).

---

## Directory Structure

```text
GAME-Agarwal-MPRA-joint-library-evaluator/
├── agarwal_joint_library
│   ├── agarwal_evaluator.def                 # Apptainer container definition          
│   ├── config.py                             # Settings (name, paths, formats, retries)
│   ├── data_loader.py                        # Loads xlsx file + backbone, builds request payload
│   ├── evaluator_content_handler.py          # Format negotiation, HTTP POST, deserialization
│   ├── evaluator_data
│   │   ├── 2023-03-03628-s5/
│   │   │   ├── 56k_measured_file.xlsx                  # Measured log2(RNA/DNA) per cell type
│   │   │   └── 56k_measured_final_sequence_file.xlsx   # 200 nt regulatory element sequences
│   │   ├── make_56k_filtered_file.py         # Data prep script
│   │   ├── README.md
│   │   └── upstream_downstream_backbone.txt  # Plasmid backbone + promoter coords
│   ├── evaluator_metrics_calculator.py       # Pearson r, cell-type specificity, and CSV output
│   └── evaluator_RestAPI.py                  # Main entry point -- client script
└── README.md
```

---
