# GeneVolt™ — GENOVEX BIOTECH

A Streamlit research prototype for EET-associated annotation screening, candidate comparison, and PDF report generation.

## Included
- Seed accession library from the supplied CSV (10 accession records; source wording retained).
- Branded dark/red GENOVEX interface and cropped logo from the supplied poster.
- Annotation screening for EET-associated marker terms in GenBank, GFF/GTF, annotated protein FASTA headers, and annotation tables.
- Transparent weighted marker evidence index and candidate comparison.
- Downloadable PDF scientific report and JSON session export.

## Important scientific boundary
The current index is a deterministic, interpretable keyword/annotation heuristic. It is **not a trained machine-learning model**, not a probability, and not a validated phenotype predictor. Gene names alone do not establish orthology, intact pathway architecture, expression, electron-transfer activity, desalination efficiency, or wastewater-treatment performance. Use curated profile-HMM/orthology workflows and electrochemical experiments to validate candidates. Raw nucleotide FASTA is not translated or gene-called by this prototype; upload annotated GenBank/GFF/protein annotations instead.

## Run locally
```bash
python -m venv .venv
source .venv/bin/activate   # Windows: .venv\\Scripts\\activate
pip install -r requirements.txt
streamlit run app.py
```

## Deploy publicly (Streamlit Community Cloud)
1. Create a GitHub repository and upload this project folder.
2. Visit https://share.streamlit.io/ and sign in with GitHub.
3. Create an app, select the repository, branch, and `app.py` as the main file.
4. Deploy. The app will receive a public HTTPS URL.

The deployment must be performed from an account controlled by the project owner. This environment cannot sign in to a hosting provider or publish to the public internet on your behalf. Keep private genomic data out of a public demo; configure access controls or a private deployment for confidential datasets.

## Suggested next scientific development phase
Replace the keyword scan with a versioned, curated EET gene-family pipeline (HMMER/Pfam/TIGRFAM or validated orthology), add assembly quality and metagenome bin completeness/contamination metrics, gene-neighbourhood analysis, phylogenetic context, and a trained model using experimentally labelled strains. Track dataset provenance, split by species/strain to reduce leakage, calibrate probabilities, and report uncertainty.
