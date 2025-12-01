#!/bin/bash
# Test Statistics Extraction Workflow - QSPIO-PDAC
# Run from qspio-pdac directory

# 1. Setup: Create metadata storage directory
mkdir -p metadata-storage

# 2. Create partial input CSV (edit this with your test statistics)
cat > batch_jobs/input/test_stats_partial.csv << 'EOF'
test_statistic_id,required_species,derived_species_description
tumor_volume_baseline,V_T.C,Total tumor volume at baseline (mm³)
tumor_doubling_time,V_T.C,Time for tumor to double in volume (days)
cd8_tumor_density,V_T.CD8,CD8+ T cell density in tumor (cells/mm³)
EOF

# 3. Enrich CSV with model and scenario context
qsp-enrich-csv test_statistic \
  scenarios/test_statistics/baseline_no_treatment_llm_input.csv \
  model_context.txt \
  scenarios/baseline_no_treatment.yaml \
  -o batch_jobs/input_data/enriched_test_stats.csv

# 4. Run extraction (--immediate for fast processing)
qsp-extract batch_jobs/input_data/enriched_test_stats.csv \
  --type test_statistic \
  --output-dir metadata-storage \
  --immediate

# 5. Check results
ls metadata-storage/to-review/test_statistics/

# 6. Run validation
qsp-validate test_statistics \
  --dir metadata-storage/to-review/test_statistics

# 7. If validation fails, fix errors
# qsp-fix test_statistics \
#   --dir metadata-storage/to-review/test_statistics \
#   --immediate
