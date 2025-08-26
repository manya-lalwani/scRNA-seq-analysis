# scRNA-seq-analysis
Workflow to perform quality control, clustering, and downstream analysis on scRNA-seq data.

To use, change settings in run_workflow.R file and run every line individually, as human input is necessary.

### Settings:
- working_dir: working directory
- control_data_path and mutant_data_path: control and mutant 10x files
- min.cells, min.features, nFeature_RNA_min, and nFeature_RNA_max, percent_mt_min (mitochondrial genes) for quality control
- sex.markers to use to regress out sex
- Clustering methods: "CCA", "RPCA", or "Harmony" are supported
- collection and subcollection of Msigdb database for gene set enrichment analysis (search https://www.gsea-msigdb.org/gsea/msigdb/mouse/collections.jsp to find datasets)
- Models to analyze cell trajectory (models on Dynverse supported, some may require additional tweaks of script)

### Running
Run every line of script individually - some human input required.
