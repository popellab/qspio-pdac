Parameter extraction automation workflow. This is not for you to create a script from, but for you to actually perform yourself:

1. Read the YAML template from 'parameters/metadata_template.yaml'
2. For this group of parameters sharing the same reference:

k_C_T1	1/day	Rate of cancer cell death by T cells 	Robertson-Tessi 2012, PMID: 22051568)
K_T_C	dimensionless	Dependence of Teff killing rate on Teff/C ratio 	Robertson-Tessi 2012, PMID: 22051568)
K_T_Treg	dimensionless	Dependence of Teff killing rate on Teff/Treg ratio 	Robertson-Tessi 2012, PMID: 22051568)
k_TGFb_deg	1/day	TGF degradtion rate 	Robertson-Tessi 2012, PMID: 22051568)
k_Th_act	1/day	Rate of T helper cell activation 	Robertson-Tessi 2012, PMID: 22051568)
k_Th_Treg	1/day	Th differentiation rate to Treg 	Robertson-Tessi 2012, PMID: 22051568)
TGFb_50	nanomolarity	Half-Maximal TGFb level for Th-to-Treg differentiation / chemoresistance development / M1-to-M2 polarization 	Robertson-Tessi 2012, PMID: 22051568)
TGFb_50_Teff	nanomolarity	Half-Maximal TGFb level for CD8 T cell inhibition 	Robertson-Tessi 2012, PMID: 22051568)


   - Print: '=== Processing Reference: {reference} ==='
   - Look for PDFs in 'sources/{reference}/' and 'sources/{reference}/converted_pdfs/'
   - If no PDFs found, print: 'SKIPPING: No PDFs found for {reference}' and finish workflow
   - List all found PDF files
   - Print: 'Found PDFs: [list of filenames]'
   
   - For each parameter row in that reference:
     - Check if parameters/base/{Name}/{author}_{year}.yaml already exists. PLEASE MATCH THE PARAMETER NAME EXACTLY, INCLUDING CASE.
     - If exists, print: 'SKIPPING: {Name} already extracted for {reference}' and continue to next parameter
     - Print: '--- Parameter: {Name} ---'
     - Print: 'Definition: {Description}'
     - Print: 'Units: {Unit}'
     - Print: 'Reference location: sources/{reference}/'
     - Print: 'Processing PDFs: [list of PDFs being analyzed]'
     
     - Read and analyze all relevant PDFs for this parameter
     - Fill YAML template with extracted data
     - Extract author and year from Reference column for filename
     - Create directory: parameters/base/{Name}/
     - Save as: parameters/base/{Name}/{author}_{year}.yaml
     - Print: 'Saved: parameters/base/{Name}/{author}_{year}.yaml'
     
   - Print: '=== Completed {reference} - Making git commit ==='
   - Git commit: 'Extract parameters for {reference}'

Scientific extraction requirements:
- Complete every YAML field, use 'not available' if missing
- Calculate parameters from figures/tables if not directly stated
- Cite specific locations: 'paper.pdf Figure 2A' or 'esm_1.pdf Table S3'
- Show unit conversions and calculations
- Cross-reference main paper and supplements for complete data

Columns for the group of parameters above that is expected:
- Name (parameter name, e.g., 'IL10_50')
- Unit (parameter units, e.g., 'picomolarity')
- Description (parameter definition)
- Reference (author info and reference details for extracting author/year)
