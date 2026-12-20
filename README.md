# RA-AlphaGenome2-Macrophage-IRF5-NFKBIE

Analysis code and source configuration for:

**Integrative prioritization of non-coding rheumatoid arthritis variants
identifies IRF5 and NFKBIE as synovial macrophage regulatory axes**

## Repository layout

- `scripts/`: RA-specific analysis and validation scripts.
- `config/`: analysis configuration.
- `DATA_REQUIREMENTS.md`: public data sources and access details.
- `requirements.txt`: Python package versions used for the analysis.

## Scope

This repository contains code and source configuration only. It intentionally
excludes the manuscript, supplementary documents, figures, processed numerical
database, raw data, local environments, and generated outputs.

## Environment

Create a Python environment and install the declared packages:

```powershell
python -m pip install -r requirements.txt
```

## Full analysis

The complete workflow starts from the public accessions listed in
`DATA_REQUIREMENTS.md` and uses the scripts in `scripts/`. Some R scripts
define the original Windows project root; update those root variables when
running from another checkout.

AlphaGenome scoring requires an `ALPHAGENOME_API_KEY` environment variable or a
local `API.txt` file. Credentials and credentials-bearing files are excluded
from version control.

## Data policy

Public source accessions are documented in `DATA_REQUIREMENTS.md`. Raw
archives, processed matrices, result tables, figures, and credentialed files
are not part of this repository. No wet-lab data are included or required.
