Parameter extraction automation workflow. This is not for you to create a script from, but for you to actually perform yourself:

1. Read the YAML template from 'parameters/metadata_template.yaml'
2. For this group of parameters sharing the same reference:

Name	Unit	Description	Reference
K_nT0_pro	cell	half-maximal peripheral proliferation of naive CD4+ T cell 	Braber 2012, PMID: 22365666
K_nT1_pro	cell	half-maximal peripheral proliferation of naive CD8+ T cell 	Braber 2012, PMID: 22365666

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
