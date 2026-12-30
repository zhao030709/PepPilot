---
name: md-trajectory-persistence-viewer
description: Pure-CPU MD trajectory binding-pose and native-contact persistence kernel (Kabsch SVD, LE/BE DCD reader, measured-observable validator gating) plus self-contained offline Mol* 5.13.0 HTML viewer exporter.
risk_tier: read_only
entrypoint: scripts/run.py
backend: local_cpu
domain: structural_validation
source_origin: PepPilot Native (adapted from matsunagalab/mdclaw MIT)
verification_tier: verified
tags: [md, trajectory, dcd, kabsch, rmsd, contacts, persistence, molstar, viewer]
---

# MD Trajectory Persistence Kernel & Offline Mol* 5.13.0 Viewer

Pure-CPU analysis and interactive 3D HTML visualization for protein-peptide MD trajectories (DCD or multi-model PDB) without OpenMM, RDKit, or MDTraj.

## Actions (`--input path.json` or `stdin`)
- `persistence`: Kabsch receptor-aligned peptide RMSD, native-contact recall, and clash metrics. Emits `md_stability_validator`-compatible `segments` ONLY when measured `times_ns`, `temperatures_k`, and `potential_energies_kj_mol` are provided.
- `molstar_html`: Self-contained offline HTML5 + Mol* 5.13.0 viewer with pinned SHA-384 SRI, water/ion stripping, and byte-budget striding.
- `analyze_and_view`: Runs both `persistence` and `molstar_html` in one structured JSON response.
