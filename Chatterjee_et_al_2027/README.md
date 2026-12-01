# CJWBb770 (OspA1-28-mRFP1 + cytoplasmic GFP) F

.
They were written and run with the assistance of Claude Sonnet 5.5 (Anthropic, 2026). The curation decisions were made by hand by the authors.

## Run order
1. `01_extract_nd2_fields.py <nd2_folder> fov`  - split the .nd2 files into one array per field (Trans, mCherry, GFP). Put only the .nd2 files used in the analysis in `<nd2_folder>`.
2. `02_segment_omnipose.py fov masks` - Omnipose 1.1.4, pretrained `bact_phase_omni`, phase channel only (`channels=[0,0]`, `diameter=None`, `rescale=None`, `mask_threshold=0`, `flow_threshold=0`, `omni=True`, `cluster=False`, `resample=True`, `tile=True`, `min_size=15`), CPU.
3. `make_curation_pages.py fov masks curation_pages` (uses `curation_page_template.html`) - builds the HTML curation tool, one page per field: keep / join / erase / draw mask. Each page exports a JSON; the combined export is `curation_decisions_exp1_combined.json` (50 fields).
4. `03_apply_curation_and_quantify.py fov masks curation_decisions_exp1_combined.json results` - builds curated masks (single, joined, hand-drawn) and the per-cell table of raw mean mCherry/GFP counts (no background subtraction). No further automatic filtering.
5. `04_violin_stats.py results/per_cell_fluorescence_bact_phase_omni_CURATED.csv figure fnt` - Kruskal-Wallis, Mann-Whitney vs PBS with Bonferroni correction, Cliff's delta, and the violin plots (STIX Two Text; put `STIXTwoText-Regular.ttf` and `STIXTwoText-Bold.ttf` in `fnt/`).

